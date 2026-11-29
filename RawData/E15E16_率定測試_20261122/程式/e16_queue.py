"""E16：7 個代表組合各自率定（流程同 E15 主案：DDS、同參數與範圍、同目標函數、從原值出發），每組 300 次，兩組並行。"""
import subprocess, sys
from multiprocessing.pool import ThreadPool
masks = [int(x) for x in sys.argv[1].split(',')]; reps = sys.argv[2] if len(sys.argv) > 2 else '300'
def job(m):
    tag = f'E16_m{m:03d}'
    with open(f'/home/claude/e15/logs/{tag}.log', 'w') as log:
        subprocess.run(['python3', '-W', 'ignore', '/home/claude/e15/code/e15_calibrate.py', tag, str(100 + m), reps, '0', 'default', f'/home/claude/e15/wsta/m{m:03d}.cli'], stdout=log, stderr=subprocess.STDOUT)
    return tag
for t in ThreadPool(2).imap_unordered(job, masks): print('finished', t, flush=True)
