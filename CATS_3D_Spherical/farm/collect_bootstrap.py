"""Sample SD (ddof=1), never SD/sqrt(N); retain all finite fits and report status."""
from pathlib import Path
import argparse,json,csv
import numpy as np
from collections import defaultdict
from common import *
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',type=Path,required=True);p.add_argument('--tasks',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();cfg=load_config(a.config);groups=defaultdict(list);missing=[];rows=[]
    for t in (json.loads(s) for s in a.tasks.read_text().splitlines() if s.strip()):
        if t['mode']!='bootstrap':continue
        path=task_output(cfg,t)/'parameters.json'
        if not path.is_file():missing.append(t['id']);continue
        d=json.loads(path.read_text());v=np.array(d['parameters'])
        if not np.isfinite(v).all():missing.append(t['id']+' nonfinite');continue
        key=(t['charge'],t['field'],t['mt'],t['qn'],t['phi']);groups[key].append((t['replica'],v,d.get('migrad_status')))
        rows.append(dict(zip(['charge','field','mt','qn','phi'],key),replica=t['replica'],Rout=v[0],Rside=v[1],Rlong=v[2],rho=v[3],migrad_status=d.get('migrad_status')))
    result=[]
    for key,entries in groups.items():
        entries.sort(key=lambda e:e[0]);v=np.array([e[1] for e in entries]);result.append(dict(selection=dict(zip(['charge','field','mt','qn','phi'],key)),replicas=[e[0] for e in entries],n=len(v),mean=v.mean(axis=0).tolist(),SD=v.std(axis=0,ddof=1).tolist() if len(v)>1 else None,covariance=np.cov(v,rowvar=False,ddof=1).tolist() if len(v)>1 else None,nonzero_migrad_status=sum(e[2]!=0 for e in entries)))
    a.output.mkdir(parents=True,exist_ok=False);atomic_json(a.output/'summary.json',dict(definition='Sample standard deviation and covariance, ddof=1; no sqrt(N) reduction, no sigma clipping, all finite fits retained; fixed purity/fraction/lambda/kernel/MC uncertainties not included; paired replica SE and qn-integral replica ME coarse-bin statistical fluctuations included; fine-ME within-bin quadrature shape fixed',groups=result,missing=missing))
    if rows:
        with (a.output/'replica_parameters.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    print(f'{len(rows)} fits collected; {len(missing)} missing/nonfinite; {a.output}')
if __name__=='__main__':main()
