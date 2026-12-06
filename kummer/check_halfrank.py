from check_source import bits_rank
import json
n=bits_rank(json.load(open('certs/contraction.json'))['half_divisor'])
assert n==21
print('Ordinary evaluation rank of the half-ideals',n)
