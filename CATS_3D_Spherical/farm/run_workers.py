"""Bounded local process queue for one allocated farm node; run under screen."""
from pathlib import Path
import argparse,json,subprocess,sys,os
from concurrent.futures import ThreadPoolExecutor,as_completed
from common import *
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',type=Path,required=True);p.add_argument('--tasks',type=Path,required=True);p.add_argument('--workers',type=int,required=True);p.add_argument('--shards',type=int,default=1);p.add_argument('--shard-index',type=int,default=0);p.add_argument('--dry-run',action='store_true');a=p.parse_args()
    if a.workers<1 or a.shards<1 or not 0<=a.shard_index<a.shards:p.error('Invalid worker/shard settings')
    cfg=load_config(a.config);tasks=[json.loads(s) for s in a.tasks.read_text().splitlines() if s.strip()];jobs=[i for i,t in enumerate(tasks) if i%a.shards==a.shard_index and not (task_output(cfg,t)/'parameters.json').is_file()]
    print(f'{len(jobs)} pending tasks; shard {a.shard_index}/{a.shards}; <= {a.workers} concurrent processes; budget ~{3*a.workers} CPUs and {8*a.workers} GiB RAM',flush=True)
    if a.dry_run:
        for i in jobs[:5]:print(i,tasks[i]['id'],task_output(cfg,tasks[i]))
        return
    def run(i):
        cmd=[sys.executable,str(FARM/'worker.py'),'--config',str(a.config.resolve()),'--tasks',str(a.tasks.resolve()),'--index',str(i)]
        env=os.environ.copy()
        for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS']:env[k]='1'
        return i,subprocess.run(cmd,env=env).returncode
    failed=0
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        futures=[pool.submit(run,i) for i in jobs]
        for f in as_completed(futures):
            i,rc=f.result();failed+=rc!=0;print('FINISHED',tasks[i]['id'],'returncode',rc,flush=True)
    print('Queue finished; failed processes:',failed,flush=True)
    if failed:raise SystemExit(1)
if __name__=='__main__':main()
