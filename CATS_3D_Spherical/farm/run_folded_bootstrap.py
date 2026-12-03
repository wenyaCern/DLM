"""Run four nominal folded fits before the paired CF bootstrap, under screen."""
from pathlib import Path
import argparse,json,subprocess,sys,datetime
from common import FARM,load_config,task_output,atomic_json

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--replicas',type=int,default=50);p.add_argument('--workers',type=int,default=4);p.add_argument('--dry-run',action='store_true');a=p.parse_args()
 if not 1<=a.replicas<=50 or a.workers<1:p.error('replicas 1..50; workers >=1')
 config=FARM/'config/bootstrap_folded_cent0to10.json';cfg=load_config(config);nominal=[];replicas=[]
 for mt in ['mt02to04','mt04to15']:
  for qn in [0,4]:
   for r in range(a.replicas+1):
    mode='bootstrap' if r else 'nominal';t=dict(mode=mode,charge='pip',field='Bplus',mt=mt,qn=qn,phi=0,replica=r,id=f'{mode}_pip_Bplus_{mt}_qn{qn}_phi0_r{r:03d}');(replicas if r else nominal).append(t)
 tasks=FARM/'tasks';tasks.mkdir(exist_ok=True);nf=tasks/'nominal_folded.jsonl';bf=tasks/f'bootstrap_folded_n{a.replicas:03d}.jsonl'
 for f,ts in [(nf,nominal),(bf,replicas)]:f.write_text(''.join(json.dumps(t)+'\n' for t in ts))
 print(f'4 nominal + {len(replicas)} bootstrap fits; {a.workers} workers, BLAS threads {cfg["blas_threads"]}. phi0 storage means source phi [0,23,11,12].',flush=True)
 if a.dry_run:return
 subprocess.run([sys.executable,str(FARM/'check_inputs.py')],check=True)
 state=FARM/'results/run_status.json';report=dict(state='running',replicas=a.replicas,workers=a.workers,started_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
 try:
  for stage,manifest,ts in [('nominal',nf,nominal),('bootstrap',bf,replicas)]:
   report['stage']=stage;atomic_json(state,report)
   subprocess.run([sys.executable,str(FARM/'run_workers.py'),'--config',str(config),'--tasks',str(manifest),'--workers',str(min(a.workers,len(ts)))],check=True)
   missing=[t['id'] for t in ts if not (task_output(cfg,t)/'parameters.json').is_file()]
   if missing:raise RuntimeError('Missing outputs: '+str(missing))
  summary=FARM/f'results/summary_n{a.replicas:03d}'
  if not summary.exists():subprocess.run([sys.executable,str(FARM/'collect_bootstrap.py'),'--config',str(config),'--tasks',str(bf),'--output',str(summary)],check=True)
  report.update(state='complete',finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),summary=str(summary));atomic_json(state,report)
 except BaseException as e:report.update(state='failed',error=repr(e));atomic_json(state,report);raise
if __name__=='__main__':main()
