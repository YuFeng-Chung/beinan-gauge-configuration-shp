import os, re, sys, csv, shutil, subprocess, time, numpy as np, pandas as pd
from multiprocessing import Pool
U="/mnt/user-data/uploads/1-2測站不足/RawData/RawData(claude整理)"
EXE="/home/claude/rgns_run/exe/swatplus-61.0.2-ifx-lin_x86_64-Rel"
WORLD=os.environ.get('WORLD','tread')            # tread / orig
TPL="/home/claude/exp/tpl_tread" if WORLD=='tread' else "/home/claude/rgns_run/base"
OUT=f"/home/claude/exp/out_{WORLD}"; RUNS=f"/home/claude/exp/runs_{WORLD}"
os.makedirs(OUT,exist_ok=True); os.makedirs(RUNS,exist_ok=True)
G=[r['file'] for r in csv.DictReader(open(f"{U}/model/03_程式/gauges.csv"))]
GXY={r['file']:(float(r['lat']),float(r['lon'])) for r in csv.DictReader(open(f"{U}/model/03_程式/gauges.csv"))}
SXY={r['name']:(float(r['lat']),float(r['lon'])) for r in csv.DictReader(open(f"{U}/model/03_程式/stations.csv"))}
ZONE=set(open("/home/claude/exp/zone.txt").read().split()) if WORLD=='tread' else set()
WL=open(f"{TPL}/weather-sta.cli").read().split('\n')
SITES=pd.read_csv(f"{U}/results/04_候選場址79個_屬性表.csv")['channel'].tolist()
KEEP_CH=set(SITES+['cha001'])
def nearest(n,keep):
    la,lo=SXY[n]; return min(keep,key=lambda g:(GXY[g][0]-la)**2+(GXY[g][1]-lo)**2)
def run(mask):
    tag=f"m{mask:03d}"; of=f"{OUT}/{tag}.npz"
    if os.path.exists(of): return tag,'skip'
    keep=[g for i,g in enumerate(G) if mask>>i&1]; d=f"{RUNS}/{tag}"
    if os.path.exists(d): shutil.rmtree(d)
    shutil.copytree(TPL,d,copy_function=os.link); os.unlink(f"{d}/weather-sta.cli")
    out=WL[:2]
    for line in WL[2:]:
        toks=list(re.finditer(r'\S+',line))
        if len(toks)<3: out.append(line); continue
        n=toks[0].group(); new=f"tr_{n}.pcp" if n in ZONE else nearest(n,keep)
        w=toks[2].end()-toks[1].end(); line=line[:toks[1].end()]+new.rjust(w)+line[toks[2].end():]; out.append(line)
    open(f"{d}/weather-sta.cli",'w',newline='\n').write('\n'.join(out))
    t0=time.time()
    with open(f"{d}/run.log",'w') as log: subprocess.run([EXE],cwd=d,stdout=log,stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL)
    ok='Execution successfully completed' in open(f"{d}/run.log").read()
    if not ok: return tag,'FAILED'
    data={}; dates=[]
    open(f"{d}/_ch.txt","w").write("\n".join(sorted(KEEP_CH))+"\n")
    filt=subprocess.run(["grep","-wF","-f",f"{d}/_ch.txt",f"{d}/channel_sd_day.txt"],capture_output=True,text=True).stdout.splitlines()
    for line in filt:
            p=line.split()
            if p[6] in KEEP_CH:
                if p[6]=='cha001': dates.append(f"{int(p[3]):04d}-{int(p[1]):02d}-{int(p[2]):02d}")
                data.setdefault(p[6],[]).append(float(p[47]))
    names=sorted(data)
    np.savez_compressed(of,flow=np.array([data[n] for n in names],dtype=np.float32),channels=np.array(names),dates=np.array(dates))
    shutil.rmtree(d)
    return tag,f"{time.time()-t0:.0f}s"
if __name__=='__main__':
    masks=[int(x) for x in sys.argv[1:]] if len(sys.argv)>1 else [int(x) for x in open(f"/home/claude/exp/masks_{WORLD}.txt").read().split()]
    with Pool(2) as p:
        for i,(t,m) in enumerate(p.imap_unordered(run,masks),1): print(f"[{i}/{len(masks)}] {t} {m}",flush=True)
