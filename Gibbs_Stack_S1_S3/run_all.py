"""Run every recovered module and write results_log2.txt."""
import subprocess, sys, os, time
HERE=os.path.dirname(os.path.abspath(__file__))
SCRIPTS=["gibbs_historical.py","sim_s1.py","sim_s2.py","sim_s3.py","data.py","temporal.py","chrono.py"]
with open(os.path.join(HERE,"results_log2.txt"),"w") as log:
    for s in SCRIPTS:
        head=f"\n{'='*72}\n{s}  ({time.strftime('%H:%M:%S')})\n{'='*72}"
        print(head); log.write(head+"\n")
        p=subprocess.run([sys.executable,"-I",os.path.join(HERE,s)],cwd=HERE,capture_output=True,text=True)
        print(p.stdout); log.write(p.stdout+"\n")
        if p.returncode: log.write(f"!! {s} exit {p.returncode}\n{p.stderr}\n")
