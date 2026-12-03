"""Execute exactly one manifest task; shared inputs read-only, unique atomic output."""
import argparse,sys,os,json,tempfile,subprocess,shutil,datetime,uuid,traceback
from pathlib import Path
from common import *
def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--config',type=Path,required=True);ap.add_argument('--tasks',type=Path,required=True);ap.add_argument('--index',type=int,required=True);args=ap.parse_args();cfg=load_config(args.config)
    if cfg.get('bootstrap_baseline') not in ['refit','fixed']:ap.error('bootstrap_baseline must be refit or fixed')
    tasks=[json.loads(s) for s in args.tasks.read_text().splitlines() if s.strip()];task=tasks[args.index];out=task_output(cfg,task)
    if (out/'parameters.json').is_file():print('SKIP complete',task['id']);return
    out.parent.mkdir(parents=True,exist_ok=True);lock=out.with_name('.'+out.name+'.lock')
    try:lock.mkdir()
    except FileExistsError:print('SKIP claimed',task['id']);return
    state=resolve(cfg['state_root'])/(task['id']+'.json');status=dict(task=task,state='running',host=os.uname().nodename,pid=os.getpid(),started_utc=datetime.datetime.now(datetime.timezone.utc).isoformat());atomic_json(state,status)
    stage=None
    try:
        if out.exists():raise ValueError('Incomplete output exists; inspect before retry: '+str(out))
        kernel=resolve(cfg['kernel']);assert digest(kernel)==cfg['kernel_sha256']
        shared=resolve(cfg['shared_root']);manifest=json.loads((shared/'manifest.json').read_text());assert manifest['kernel_sha256']==cfg['kernel_sha256']
        for name,info in manifest['files'].items():assert (shared/name).stat().st_size==info['bytes']
        package=resolve(cfg['package_root']);sys.path.insert(0,str(package/'fit'))
        from raw_inputs import open_root,load_counts,prepare_job
        import numpy as np
        local=dict(cfg);local['lambda_file']=str(resolve(cfg['lambda_files'][task['charge']]));local['smearing_file']=str(resolve(cfg['smearing_file']));local['kernel']=str(kernel)
        local['samples']=json.loads(json.dumps(cfg['samples']));sample=local['samples'][task['mt']]
        job=dict(task,mt_indices=sample['raw_mt_indices'],lambda_object=sample['lambda_object'])
        bootstrap=task['mode']=='bootstrap';nominal=None
        if not bootstrap and task['mt'] in cfg.get('warm_start_mt',[]):
            candidates=[]
            for p in (out.parent).glob('qn'+str(task['qn'])+'_phi*/parameters.json'):
                try:
                    d=json.loads(p.read_text());phi=int(d['selection']['phi']);v=np.asarray(d['parameters'],dtype=float)
                    if v.shape==(4,) and np.isfinite(v).all():candidates.append((min(abs(phi-task['phi']),24-abs(phi-task['phi'])),str(p),v.tolist()))
                except (ValueError,KeyError,OSError):pass
            if candidates:
                _,seed_path,seed=min(candidates);sample['initial_radii']=seed
        if bootstrap:
            nominal=json.loads((nominal_output(cfg,task)/'parameters.json').read_text());sample['initial_radii']=nominal['parameters']
        se,me=open_root(raw_path(cfg,task,'SE')),open_root(raw_path(cfg,task,'ME'))
        scratch=resolve(cfg['scratch_root']) if cfg.get('scratch_root') else None
        if scratch:scratch.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(prefix='cats_task_',dir=scratch) as t:
            t=Path(t);work=t/'work'
            override=nominal['baseline'] if bootstrap and cfg['bootstrap_baseline']=='fixed' else None
            init=nominal['baseline']['parameters'] if bootstrap and override is None else None
            prepare_job(package,job,se,me,work,local,baseline_override=override,baseline_initial=init,baseline_hesse=not bootstrap)
            cmd=[str(resolve(cfg['executable'])),str(work),'gaussian',str(sample['long_lived_fraction']),'--beta-t','0','--c-delta-t','0','--me-bin-weights',str(shared/'me_box_weights.bin')]
            if bootstrap:cmd+=['--skip-hesse','--parameters-only']
            else:
                _,coarse,_=load_counts(se,me,sample['raw_mt_indices'],task['qn'],task['phi'],me_qn_indices=cfg.get('me_qn_indices'))
                values=np.fromfile(shared/'fine_me_slices.bin',dtype='<f8',offset=8).reshape(3,500,50,50).copy()
                for axis in range(3):
                    other=[k for k in range(3) if k!=axis]
                    for i in range(20):
                        for j in range(2):
                            for k in range(2):
                                bins=[0,0,0];bins[axis]=i+1;bins[other[0]]=10+j;bins[other[1]]=10+k;slab=values[axis,i*25:(i+1)*25,j*25:(j+1)*25,k*25:(k+1)*25]
                                if slab.sum()<=0:raise ValueError('Empty fine ME box')
                                slab*=coarse.GetBinContent(*bins)/slab.sum()
                with (t/'slices.bin').open('wb') as stream:stream.write(b'MESLICE2');values.astype('<f8').tofile(stream)
                del values
                cmd+=['--me-slice-weights',str(t/'slices.bin')]
            env=os.environ.copy()
            for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS']:env[k]='1'
            blas_threads=int(cfg.get('blas_threads',1))
            if not 1<=blas_threads<=64:raise ValueError('blas_threads must be within 1..64')
            for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','VECLIB_MAXIMUM_THREADS']:env[k]=str(blas_threads)
            subprocess.run(cmd,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,env=env,check=True)
            pars=json.loads((work/'result.json').read_text())
            if not np.isfinite(pars['parameters']).all():raise ValueError('Nonfinite fit parameters')
            pars.pop('calls',None);pars.pop('seconds',None);pars['parameter_names']=['Rout_fm','Rside_fm','Rlong_fm','rho'];pars['baseline']=json.loads((work/'baseline_parameters.json').read_text());pars['selection']={k:task[k] for k in ['charge','field','mt','qn','phi']};pars['replica']=task['replica'];pars['ME_qn_indices']=cfg.get('me_qn_indices') or [task['qn']];pars['plot_mode']=cfg.get('plot_mode','full');pars['blas_threads']=blas_threads;pars['packed_selection']=cfg.get('packed_selection');pars['hesse_run']=not bootstrap;pars['bootstrap_baseline']=cfg['bootstrap_baseline'] if bootstrap else None;pars['kernel_sha256']=cfg['kernel_sha256'];pars['ME_model_averaging']=manifest['report']
            if bootstrap:pars['error_definition']='Bootstrap uses ensemble sample SD/covariance; per-task errors are approximate MIGRAD errors, not HESSE.'
            stage=out.with_name('.'+out.name+'.staging.'+uuid.uuid4().hex);stage.mkdir();atomic_json(stage/'parameters.json',pars)
            if not bootstrap:
                shutil.move(str(work/'fit_result.root'),stage/'fit_result.root')
                plot_mode=cfg.get('plot_mode','full')
                if plot_mode not in ['none','compact','full']:raise ValueError('plot_mode must be none, compact or full')
                if plot_mode!='none':
                    from plot_slices import save_slice_pngs,save_compact_preview
                    if plot_mode=='compact':save_compact_preview(stage/'fit_result.root',stage,pars['selection'])
                    else:save_slice_pngs(stage/'fit_result.root',stage,pars['selection'])
            stage.rename(out);stage=None
        se.Close();me.Close();status['state']='complete';print('DONE',task['id'])
    except Exception as exc:
        status.update(state='failed',error=repr(exc));raise
    finally:
        if stage and stage.exists():shutil.rmtree(stage)
        status['finished_utc']=datetime.datetime.now(datetime.timezone.utc).isoformat();atomic_json(state,status);lock.rmdir()
if __name__=='__main__':main()
