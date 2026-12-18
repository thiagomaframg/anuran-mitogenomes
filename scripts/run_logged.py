#!/usr/bin/env python3
import sys,subprocess,datetime, pathlib
name=sys.argv[1]; cmd=sys.argv[2:]
log=pathlib.Path("mitogenome_pipeline/logs")/(name+".log")
log.parent.mkdir(parents=True,exist_ok=True)
with log.open("a") as f:
 f.write(f"DATE {datetime.datetime.now().isoformat()}\nCMD {' '.join(cmd)}\n")
 p=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
 f.write(p.stdout+f"\nEXIT {p.returncode}\n")
print(p.stdout,end=""); sys.exit(p.returncode)
