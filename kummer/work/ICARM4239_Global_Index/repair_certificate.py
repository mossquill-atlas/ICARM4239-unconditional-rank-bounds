"""Record the full labelled divisor of the supplemental principal element x-alpha."""
from collections import Counter
from pathlib import Path
import json
from math import prod
from sympy import factorint

root = Path(__file__).resolve().parent
field = json.loads((root/'base/inputs.json').read_text())
a,b,c,d = (int(field[k]) for k in 'abcd')
x = 126370293652695
value = ((a*x+b)*x+c)*x+d
factors = sorted((int(q), int(e)) for q,e in factorint(value).items())
support = set((root/'work/labels.txt').read_text().splitlines())
signed = Counter({f'{q}:{x%q}': e for q,e in factors})
for p,e in factorint(a).items():
    signed[f'{p}:{p}'] -= int(e)
extra = '15389161:12840333'
assert prod(q**e for q,e in factors)==value and signed[extra]==1
assert {q for q,e in signed.items() if e and q not in support}=={extra}
cert = dict(x=x,y=1,binary_value=value,factorization=factors,
            signed_divisor=sorted([[q,e] for q,e in signed.items() if e]),
            additional_label=extra)
(root/'certs/repair.json').write_text(json.dumps(cert,indent=2)+'\n')
print('Verified and recorded all', len(cert['signed_divisor']), 'signed valuations of x-alpha.')
