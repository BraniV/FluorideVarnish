"""run every analysis"""
import os, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = ["repro.py", "extend.py", "ss_check.py", "check_gugwad.py",
           "check_assurance.py", "check_Bcoding.py", "check_burden.py",
           "check_tagliaferro.py", "check_priors.py"]
NOISE = ("Initializing NUTS", "Multiprocess sampling", "Sequential sampling", "NUTS: [", "Sampling 4 chains", "took ",
         "divergence", "Increase `target_accept`", "INFO", "WARNING")

if __name__ == "__main__":
    log_path = os.path.join(HERE, "results_log.txt")
    with open(log_path, "w", encoding="utf-8") as log:
        for i, s in enumerate(SCRIPTS, 1):
            head = f"\n{'=' * 70}\n[{i}/{len(SCRIPTS)}] {s}  ({time.strftime('%H:%M:%S')})\n{'=' * 70}"
            print(head, flush=True); log.write(head + "\n")
            p = subprocess.run([sys.executable, os.path.join(HERE, s)], cwd=HERE,
                               capture_output=True, text=True)
            lines = [l for l in (p.stdout + p.stderr).splitlines()
                     if l.strip() and not any(n in l for n in NOISE)]
            out = "\n".join(lines)
            print(out, flush=True); log.write(out + "\n"); log.flush()
            if p.returncode != 0:
                msg = f"!! {s} failed (exit code {p.returncode}); see the error above."
                print(msg); log.write(msg + "\n")
   
