import time,resource,subprocess,sys,json
from pathlib import Path
target=sys.argv[1]; t=time.monotonic()
p=subprocess.run(sys.argv[2:]); r=resource.getrusage(resource.RUSAGE_CHILDREN)
Path(target).write_text(json.dumps(dict(returncode=p.returncode,seconds=round(time.monotonic()-t,3),user_seconds=r.ru_utime,system_seconds=r.ru_stime,peak_KiB=r.ru_maxrss),indent=2)+'\n')
sys.exit(p.returncode)
