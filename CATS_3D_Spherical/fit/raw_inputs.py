"""Read differential SE and configurable qn-summed ME; keep field and phi labels."""
from pathlib import Path
import json
from ctypes import c_int, c_double
import numpy as np
import ROOT as R
R.gROOT.SetBatch(True)
R.TH1.AddDirectory(False)

def open_root(path):
    f=R.TFile.Open(str(path))
    if not f or f.IsZombie() or f.TestBit(R.TFile.kRecovered):
        raise ValueError('Invalid ROOT file: '+str(path))
    return f

def read_list(path):
    result={}
    for number,line in enumerate(Path(path).read_text().splitlines(),1):
        if not line.strip() or line.lstrip().startswith('#'):continue
        field,kind,name=line.split(None,2)
        if field not in ['Bplus','Bminus'] or kind not in ['SE','ME']:
            raise ValueError(f'Invalid list entry at line {number}')
        if kind in result.setdefault(field,{}):raise ValueError('Duplicate list entry')
        p=Path(name)
        if not p.is_file():raise ValueError('Missing raw input: '+name)
        result[field][kind]=p
    if not result or any(set(v)!= {'SE','ME'} for v in result.values()):
        raise ValueError('Every field requires one SE and one ME file')
    return result

def load_counts(se,me,mt_indices,qn,phi,me_qn_indices=None,phi_indices=None):
    """Sum raw counts at requested labels; optional phi merge leaves OSL bins unchanged."""
    me_qns=[qn] if me_qn_indices is None else list(me_qn_indices)
    phis=[phi] if phi_indices is None else list(phi_indices)
    if not me_qns or len(set(me_qns))!=len(me_qns) or any(q not in range(5) for q in me_qns):
        raise ValueError('ME qn indices must be unique labels within 0..4')
    if not phis or len(set(phis))!=len(phis) or any(p not in range(24) for p in phis):
        raise ValueError('Phi indices must be unique labels within 0..23')
    output=[];provenance=[]
    for f,kind,key in [(se,'SE','same3d'),(me,'ME','mixed3d')]:
        hsum=None
        for mt in mt_indices:
            for source_qn in ([qn] if kind=='SE' else me_qns):
                for source_phi in phis:
                    label=f'mt{mt}_qn{source_qn}_phi{source_phi}';d=f.Get(label)
                    if not d:raise ValueError('Missing raw label: '+label)
                    h=d.Get(key)
                    if not h or not h.InheritsFrom('TH3'):raise ValueError('Missing TH3: '+label+'/'+key)
                    axes=[h.GetXaxis(),h.GetYaxis(),h.GetZaxis()]
                    if any(a.GetNbins()!=20 or abs(a.GetXmin()+.2)>1e-10 or abs(a.GetXmax()-.2)>1e-10 for a in axes):raise ValueError('Expected original 20MeV/c signed 20^3 grid')
                    if hsum is None:
                        hsum=h.Clone('same' if kind=='SE' else 'mixed');hsum.SetDirectory(0)
                        if not hsum.GetSumw2N():hsum.Sumw2()
                    else:hsum.Add(h)
                    provenance.append(dict(distribution=kind,label=label,integral=h.Integral(),mt_range=[d.Get('mt_low').GetVal(),d.Get('mt_high').GetVal()],phi_range_rad=[d.Get('phi_low_rad').GetVal(),d.Get('phi_high_rad').GetVal()]))
        output.append(hsum)
    return *output,provenance


def coordinates(h):
    return np.array([[h.GetXaxis().GetBinCenter(i),h.GetYaxis().GetBinCenter(j),h.GetZaxis().GetBinCenter(k)] for i in range(1,21) for j in range(1,21) for k in range(1,21)])

def values(h):
    return np.array([h.GetBinContent(i,j,k) for i in range(1,21) for j in range(1,21) for k in range(1,21)])

def baseline_prefit(q,s,m,exposure,initial=None,hesse=True):
    outer=(np.max(abs(q),axis=1)>=.08-1e-10)&(s+m>0)
    bas=np.column_stack([q,q*q,q[:,0]*q[:,1],q[:,0]*q[:,2],q[:,1]*q[:,2]])
    mu=bas[outer].mean(axis=0);bas-=mu
    def baseline(v):
        x,y,z=q.T
        return (v[0]+bas@v[1:10])*(1-(v[10]+(v[15]-v[10])*x*x/.04)*np.exp(-.5*(((y-v[11]*x)/v[12])**2+((z-v[14]*x)/v[13])**2)))
    ss,mm=s[outer],m[outer];tt=ss+mm
    def objective(v):
        ratio=exposure*baseline(v)[outer]
        if np.any(ratio<=0) or not np.isfinite(ratio).all():return 1e30
        with np.errstate(divide='ignore',invalid='ignore'):
            return float(2*np.sum(np.where(ss>0,ss*np.log(np.maximum(ss,1e-300)*(1+ratio)/(ratio*tt)),0)+np.where(mm>0,mm*np.log(np.maximum(mm,1e-300)*(1+ratio)/tt),0)))
    def fcn(n,grad,f,par,flag):f.value=objective(np.array([par[i] for i in range(16)]))
    minim=R.TMinuit(16);minim.SetPrintLevel(-1);minim.SetFCN(fcn)
    names=['p0','out','side','long','out2','side2','long2','outSide','outLong','sideLong','bandAmp0','slope','widthPerp','widthLong','longSlope','bandAmpEdge']
    seed=list(initial) if initial is not None else [1]+[0]*9+[.01,0,.03,.03,0,.003];steps=[.001]+[.01]*3+[.05]*6+[.001,.02,.002,.002,.02,.001]
    bounds=[(.5,1.5)]+[(0,0)]*9+[(0,.08),(-1,1),(.008,.08),(.008,.10),(-1,1),(0,.08)]
    for i in range(16):
        minim.DefineParameter(i,names[i],seed[i],steps[i],*bounds[i])
        if i in [7,8,9,14]:minim.FixParameter(i)
    status=c_int();minim.mnexcm('MIGRAD',np.array([5000.,.1]),2,status);migrad=status.value
    if hesse:minim.mnexcm('HESSE',np.array([1000.]),1,status)
    pars=[];errors=[]
    for i in range(16):
        v,e=c_double(),c_double();minim.GetParameter(i,v,e);pars.append(v.value);errors.append(e.value)
    cov=np.zeros(256);minim.mnemat(cov,16)
    report=dict(parameters=pars,errors=errors,names=names,basis_mean=mu.tolist(),covariance=cov.reshape(16,16).tolist(),fixed_indices=[7,8,9,14],PML=objective(np.array(pars)),ndf=int(outer.sum())-12,migrad_status=migrad,definition='B-only raw SE/ME outer prefit, +/-0.2 cube excluding central +/-0.08; no boost, no Coulomb/QS in prefit; fixed exposure')
    return baseline(np.array(pars)),report

def prepare_job(base,job,se,me,out,cfg,baseline_override=None,baseline_initial=None,baseline_hesse=True):
    same,mixed,components=load_counts(se,me,job['mt_indices'],job['qn'],job['phi'],me_qn_indices=cfg.get('me_qn_indices'),phi_indices=job.get('phi_indices'))
    q=coordinates(same);s,m=values(same),values(mixed)
    mask=(np.linalg.norm(q,axis=1)>=.12)&(np.linalg.norm(q,axis=1)<.18)&(abs(q[:,1])>abs(q[:,0])+.04)
    if m[mask].sum()<=0 or s[mask].sum()<=0:raise ValueError('Empty normalization region')
    exposure=float(s[mask].sum()/m[mask].sum())
    data=same.Clone('data');data.Sumw2();data.Divide(mixed);data.Scale(1/exposure)
    if baseline_override is None:
        background,bp=baseline_prefit(q,s,m,exposure,initial=baseline_initial,hesse=baseline_hesse)
    else:
        bp=baseline_override;v=np.array(bp['parameters']);mu=np.array(bp['basis_mean']);x,y,z=q.T
        basis=np.column_stack([q,q*q,x*y,x*z,y*z])-mu
        background=(v[0]+basis@v[1:10])*(1-(v[10]+(v[15]-v[10])*x*x/.04)*np.exp(-.5*(((y-v[11]*x)/v[12])**2+((z-v[14]*x)/v[13])**2)))
    lf=open_root(base/cfg['lambda_file']);rf=open_root(base/cfg['smearing_file'])
    lam=lf.Get(job['lambda_object']);assert lam
    responses=[]
    for ax in ['out','side','long']:
        h=rf.Get(f"{job['mt']}/hTrueQ{ax}VsQ{ax}");assert h and h.GetNbinsX()==200 and h.GetNbinsY()==200
        if min(sum(h.GetBinContent(i,j) for i in range(202)) for j in range(1,201))<=0:raise ValueError('Empty response column: '+ax)
        responses.append(h.Clone('response'+ax))
    out.mkdir(parents=True,exist_ok=False)
    f=R.TFile(str(out/'inputs.root'),'RECREATE');assert not f.IsZombie()
    same.Write();mixed.Write();data.Write();lam.Clone('lambda_gen').Write()
    for h in responses:h.Write()
    bg=data.Clone('background_at_mean');bg.Reset();means=[data.Clone('mean'+ax) for ax in ['out','side','long']]
    for h in means:h.Reset()
    for n,(i,j,k) in enumerate(( (i,j,k) for i in range(1,21) for j in range(1,21) for k in range(1,21))):
        bg.SetBinContent(i,j,k,float(background[n]))
        for a,h in enumerate(means):h.SetBinContent(i,j,k,float(q[n,a]))
    bg.Write()
    for h in means:h.Write()
    seed=cfg['samples'][job['mt']]['initial_radii'];hp=R.TH1D('initial_parameters','',len(seed),0,len(seed))
    for i,v in enumerate(seed):hp.SetBinContent(i+1,v)
    hp.Write();R.TParameter('double')('exposure',exposure).Write()
    hb=R.TH1D('baseline_parameters','',16,0,16);hm=R.TH1D('baseline_basis_mean','',9,0,9);hc=R.TH2D('baseline_covariance','',16,0,16,16,0,16)
    for i in range(16):
        hb.SetBinContent(i+1,bp['parameters'][i]);hb.SetBinError(i+1,bp['errors'][i]);hb.GetXaxis().SetBinLabel(i+1,bp['names'][i])
        for j in range(16):hc.SetBinContent(i+1,j+1,bp['covariance'][i][j])
    for i,v in enumerate(bp['basis_mean']):hm.SetBinContent(i+1,v)
    hb.Write();hm.Write();hc.Write()
    meta=dict(job=job,SE=same.Integral(),ME=mixed.Integral(),raw_components=components,field_merged=False,phi_merged=len(job.get('phi_indices',[job['phi']]))>1,phi_indices=job.get('phi_indices',[job['phi']]),OSL_bins_reflected=False,ME_qn_indices=cfg.get('me_qn_indices') or [job['qn']],SE_qn=job['qn'],exposure=exposure,lambda_file=cfg['lambda_file'],smearing_file=cfg['smearing_file'],long_lived_applied_in_input=False,betaT=cfg.get('betaT',0),cDeltaTimeFm=cfg.get('cDeltaTimeFm',0),mean_q='geometric Data-bin centers')
    R.TNamed('preparation',json.dumps(meta)).Write();f.Close();lf.Close();rf.Close()
    (out/'preparation.json').write_text(json.dumps(meta,indent=2)+'\n');(out/'baseline_parameters.json').write_text(json.dumps(bp,indent=2)+'\n');(out/'gaussian_seed.txt').write_text(' '.join(map(str,seed))+'\n')
    (out/'radial_wavefunction_legendre.bin').symlink_to((base/cfg['kernel']).resolve())
    return meta
