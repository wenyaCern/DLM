"""Save fine pointwise and Data-bin model-average slice PNGs and ROOT canvases."""
from pathlib import Path
import uuid
import ROOT as R
R.gROOT.SetBatch(True);R.gStyle.SetOptStat(0)

def save_slice_pngs(root_path,output_directory,selection=None):
    root_path=Path(root_path);out=Path(output_directory)
    f=R.TFile.Open(str(root_path),'UPDATE')
    if not f or f.IsZombie():raise ValueError('Invalid fit result: '+str(root_path))
    canvases=[];keep=[]
    sampling=f.Get('PML_model_sampling');weighted=bool(sampling and 'ME weighted' in sampling.GetTitle())
    try:
        for a,axis in enumerate(['out','side','long']):
            raw=f.Get('CF_data_'+axis);fine=f.Get('CF_fitted_'+axis);basefine=f.Get('Baseline_'+axis)
            if not all([raw,fine,basefine]):raise ValueError('Missing '+axis+' slices')
            modes=['fine']
            if weighted:modes.append('MEaverage')
            for mode in modes:
                token=uuid.uuid4().hex;data=raw.Clone('draw_data_'+token)
                if mode=='fine':
                    fit=fine.Clone('draw_fit_'+token);baseline=basefine.Clone('draw_baseline_'+token)
                    label='Fit: ME-weighted two-axis average';blabel='Baseline: same ME-weighted average'
                else:
                    used=f.Get('CF_model_used_'+axis);base3d=f.Get('Baseline');fit=R.TGraph();baseline=R.TGraph()
                    fit.SetName('CF_fitted_MEaverage_'+axis);baseline.SetName('Baseline_MEaverage_'+axis)
                    savedBase=f.Get('Baseline_MEaverage_'+axis)
                    for i in range(1,21):
                        bins=[11,11,11];bins[a]=i;x=data.GetXaxis().GetBinCenter(i)
                        fit.SetPoint(i-1,x,used.GetBinContent(i))
                        baseline.SetPoint(i-1,x,savedBase.Eval(x) if savedBase else base3d.GetBinContent(*bins))
                    f.cd();fit.Write('',R.TObject.kOverwrite);baseline.Write('',R.TObject.kOverwrite)
                    label='Fit: ME-weighted bin models';blabel='Baseline: same ME-weighted average'
                c=R.TCanvas('draw_'+token,'',900,780);c.SetMargin(.15,.04,.16,.24)
                vals=[data.GetBinContent(i)+data.GetBinError(i) for i in range(1,data.GetNbinsX()+1)]+[fit.GetPointY(i) for i in range(fit.GetN())]
                low=min(.98,min(baseline.GetPointY(i) for i in range(baseline.GetN()))-.015)
                high=max(vals)+max(.04,.12*(max(vals)-low))
                frame=c.DrawFrame(-.2,low,.2,high);frame.SetTitle(';q_{'+axis+'} (GeV/c);C(q)')
                for ax in [frame.GetXaxis(),frame.GetYaxis()]:ax.SetTitleSize(.045);ax.SetLabelSize(.038);ax.CenterTitle(False)
                frame.GetYaxis().SetTitleOffset(1.35)
                data.SetMarkerStyle(20);data.SetMarkerSize(.8);data.SetMarkerColor(R.kBlack);data.SetLineColor(R.kBlack)
                fit.SetLineColor(R.kRed+1 if mode=='MEaverage' else R.kBlack);fit.SetLineWidth(2);fit.SetLineStyle(1)
                baseline.SetLineColor(R.kGray+2);baseline.SetLineWidth(2);baseline.SetLineStyle(7)
                baseline.Draw('L SAME');fit.Draw('L SAME');data.Draw('E1 SAME')
                leg=R.TLegend(.16,.79,.96,.995);leg.SetFillStyle(0);leg.SetBorderSize(0);leg.SetTextSize(.029)
                if selection:
                    mt='0.2#minus0.4' if selection['mt']=='mt02to04' else '0.4#minus1.5';charge='#pi^{+}#pi^{+}' if selection['charge']=='pip' else '#pi^{-}#pi^{-}'
                    leg.SetHeader(f"0#minus10%, {charge}, {selection['field']}, m_{{T}} {mt}, q_{{2}} bin {selection['qn']}, #varphi bin {selection['phi']}")
                leg.AddEntry(data,'Data, |q_{other}| < 0.02 GeV/c','lep');leg.AddEntry(fit,'Fit','l');leg.AddEntry(baseline,'Baseline','l');leg.Draw()
                png=out/f'slice_{axis}_{mode}.png';c.SaveAs(str(png));f.cd();c.Write(f'canvas_slice_{axis}_{mode}',R.TObject.kOverwrite)
                canvases.append(c);keep.extend([data,fit,baseline,frame,leg])
    finally:
        for c in canvases:c.Close()
        f.Close()

def save_compact_preview(root_path, output_directory, selection=None):
    """One low-resolution three-panel preview; keep numerical ROOT slices, no canvases."""
    f=R.TFile.Open(str(root_path),'READ')
    if not f or f.IsZombie():raise ValueError('Invalid fit result: '+str(root_path))
    c=None;keep=[]
    try:
        c=R.TCanvas('preview_'+uuid.uuid4().hex,'',1200,440);c.Divide(3,1,0,0)
        for a,axis in enumerate(['out','side','long']):
            c.cd(a+1);R.gPad.SetMargin(.16,.035,.16,.22)
            data=f.Get('CF_data_'+axis);fit=f.Get('CF_fitted_'+axis);baseline=f.Get('Baseline_'+axis)
            if not all([data,fit,baseline]):raise ValueError('Missing '+axis+' slices')
            maximum=max([data.GetBinContent(i)+data.GetBinError(i) for i in range(1,data.GetNbinsX()+1)]+[fit.GetPointY(i) for i in range(fit.GetN())])
            low=min(.98,min(baseline.GetPointY(i) for i in range(baseline.GetN()))-.015)
            frame=R.gPad.DrawFrame(-.2,low,.2,maximum+max(.04,.12*(maximum-low)));frame.SetTitle(';q_{'+axis+'} (GeV/c);C(q)')
            for ax in [frame.GetXaxis(),frame.GetYaxis()]:ax.SetTitleSize(.052);ax.SetLabelSize(.043);ax.CenterTitle(False)
            frame.GetYaxis().SetTitleOffset(1.3)
            data.SetMarkerStyle(20);data.SetMarkerSize(.55);data.SetMarkerColor(R.kBlack);data.SetLineColor(R.kBlack)
            fit.SetLineColor(R.kBlack);fit.SetLineWidth(1);fit.SetLineStyle(1)
            baseline.SetLineColor(R.kGray+2);baseline.SetLineWidth(1);baseline.SetLineStyle(7)
            baseline.Draw('L SAME');fit.Draw('L SAME');data.Draw('E1 SAME')
            leg=R.TLegend(.17,.79,.97,.99);leg.SetFillStyle(0);leg.SetBorderSize(0);leg.SetTextSize(.034)
            if selection:
                mt='0.2#minus0.4' if selection['mt']=='mt02to04' else '0.4#minus1.5'
                leg.SetHeader(f"{selection['field']}, m_{{T}} {mt}, qn{selection['qn']}, #varphi{selection['phi']}")
            leg.AddEntry(data,'Data, |q_{other}| < 0.02 GeV/c','lep');leg.AddEntry(fit,'Fit','l');leg.AddEntry(baseline,'Baseline','l');leg.Draw();keep.extend([frame,leg,data,fit,baseline])
        c.SaveAs(str(Path(output_directory)/'slices_preview.png'))
    finally:
        if c:c.Close()
        f.Close()
