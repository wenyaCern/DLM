from pathlib import Path
import json,os,hashlib
FARM=Path(__file__).resolve().parent

def load_config(path):return json.loads(Path(path).resolve().read_text())
def resolve(value):
    if value is None:raise ValueError('Required input not configured')
    text=os.path.expandvars(str(value))
    if '$' in text:raise ValueError('Unresolved environment variable: '+text)
    p=Path(text).expanduser()
    return p.resolve() if p.is_absolute() else (FARM/p).resolve()
def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    return h.hexdigest()
def atomic_json(path,data):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);tmp=path.with_name(path.name+'.tmp.'+str(os.getpid()));tmp.write_text(json.dumps(data,indent=2)+'\n');tmp.replace(path)
def task_output(cfg,task):
    root=resolve(cfg['nominal_root' if task['mode']=='nominal' else 'bootstrap_root'])
    p=root/task['charge']/task['field']/task['mt']/f"qn{task['qn']}_phi{task['phi']}"
    return p if task['mode']=='nominal' else p/f"replica_{task['replica']:03d}"
def nominal_output(cfg,task):
    return resolve(cfg['nominal_root'])/task['charge']/task['field']/task['mt']/f"qn{task['qn']}_phi{task['phi']}"
def raw_path(cfg,task,kind):
    pattern=cfg['nominal_pattern'] if task['mode']=='nominal' else cfg['replica_pattern']
    return resolve(cfg['data_roots'][task['charge']])/pattern.format(field=task['field'],kind=kind,replica=task['replica'])
