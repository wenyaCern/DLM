"""Validate the external folded-bootstrap input pack without changing inputs."""
from pathlib import Path
import argparse,hashlib,json,os
from common import FARM,load_config,resolve

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--skip-sha256',action='store_true');a=p.parse_args()
 if not os.environ.get('FARM_INPUT_ROOT'):p.error('Export FARM_INPUT_ROOT to the uploaded CATS_3D_Spherical input directory.')
 root=resolve(os.environ['FARM_INPUT_ROOT']);req=load_config(FARM/'config/input_requirements_cent0to10.json');fail=[]
 for item in req['files']:
  f=root/item['path']
  if not f.is_file():fail.append('missing: '+str(f));continue
  if f.stat().st_size!=item['bytes']:fail.append('size mismatch: '+str(f));continue
  if not a.skip_sha256:
   h=hashlib.sha256()
   with f.open('rb') as stream:
    for block in iter(lambda:stream.read(1024*1024),b''):h.update(block)
   if h.hexdigest()!=item['sha256']:fail.append('SHA256 mismatch: '+str(f))
 if fail:raise SystemExit('\n'.join(fail))
 import ROOT as R
 R.gROOT.SetBatch(True)
 data=root/'farm/bootstrap_inputs_cent0to10';manifest=load_config(data/'manifest.json')
 assert manifest['centrality']=='0-10%' and manifest['charge']=='pip' and manifest['field']=='Bplus' and manifest['replicas']==50
 assert manifest['source_phi_indices']==[0,23,11,12]
 for r in range(51):
  name='nominal.root' if r==0 else f'replica_{r:03d}.root';f=R.TFile.Open(str(data/name));assert f and not f.IsZombie(),name
  selection=json.loads(f.Get('source_selection').GetTitle());assert selection['replica']==r and selection['source_phi_indices']==[0,23,11,12] and selection['ME_source_qn']==list(range(5))
  for mt in [0,1]:
   for q,key in [(0,'same3d'),(4,'same3d'),(0,'mixed3d')]:
    h=f.Get(f'mt{mt}_qn{q}_phi0/{key}');assert h and h.InheritsFrom('TH3'),name
    for ax in [h.GetXaxis(),h.GetYaxis(),h.GetZaxis()]:assert ax.GetNbins()==20 and abs(ax.GetXmin()+.2)<1e-10 and abs(ax.GetXmax()-.2)<1e-10
    expected=selection['samples'][str(mt)]['ME' if key=='mixed3d' else 'SE']
    if key=='same3d':expected=expected[str(q)]
    assert h.Integral()==expected['integral'] and h.GetSumw2N()>0,name
  f.Close()
 print(f'PASS: {len(req["files"])} external files, 51 paired count ROOTs, original signed 20^3 binning, four phi sums and qn-integral ME verified. No fit started.')
if __name__=='__main__':main()
