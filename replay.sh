#!/usr/bin/env bash
set -euo pipefail
python -c 'import sys; sys.exit(0 if __debug__ else 1)' || { echo "Run Python with assertions enabled."; exit 2; }
ROOT=$(cd "$(dirname "$0")" && pwd)
R=$ROOT/run; B=$ROOT/baseline; C=$ROOT/new; K=$ROOT/kummer; G=$K/work/ICARM4239_Global_Index
mkdir -p "$R" "$K/records" "$K/work" "$G/work" "$G/certs" "$G/records" "$R/times"
cd "$R"
timed() { local name="$1";shift; python "$G/meter.py" "$R/times/$name.json" "$@" >"$R/$name.log" 2>&1 || { cat "$R/$name.log";return 1; }; tail -c 850 "$R/$name.log";echo; }
if test "${1:-}" = --full;then
 (
 cd "$G"
 timed compile cc -O3 -march=native -pthread base/reference.c -o work/ref
 timed source python relations.py
 timed bind bash -ec 'g++ -O3 buildrows.cpp -o work/buildrows; g++ -O3 closure.cpp -o work/closure; work/buildrows <work/rank.bin; work/closure; python check_relations.py; python bind_matrix.py; python bind_core.py'
 export CHECK_RANK_MEM_MB=4700 CHECK_RANK_TMP_MB=11200 CHECK_RANK_TMPDIR="$G/work"
 timed dense bash -ec 'work/ref rank 5 <work/rank.bin'
 grep -Fx 'rank 335904 rankL 309004 large 309004 dimV 26900' "$R/dense.log"
 )
 (
 cd "$K"
 timed half_ideals bash -ec 'python work/ICARM4239_Global_Index/repair_certificate.py; python prepare.py; for t in diagonals probe_rows;do g++ -O3 "$t.cpp" -lgmpxx -lgmp -o "work/$t"; "work/$t";done;python check_source.py; python check_halfrank.py'
 )
fi
timed labels python "$B/from_public.py" "$G/work/icarm4239.json.gz" "$R/labels.gz"
timed field python "$C/projection.py" "$B" "$R/labels.gz"
timed reduction python "$B/elliptic_local.py"
timed rose python "$C/relations_new.py" "$B/field" "$R/labels.gz" "$C/generators.json" "$R/relations.json"
cmp "$R/relations.json" "$ROOT/expected/relations.json"
timed split bash -ec 'g++ -O3 "$1/residue/split.cpp" -lgmpxx -lgmp -o split; ./split 1 "$1/residue/poly.txt" >all_split.tsv;cmp all_split.tsv "$1/residue/large_splitting.tsv";python "$1/residue/check_small.py";python "$2/checks/residue_cap.py" "$1"' -- "$B" "$ROOT"
timed squares bash -ec 'python "$2/checks/square_labels.py" "$1" labels.gz labelper.bin;g++ -O3 "$2/checks/square_primes.cpp" -lgmpxx -lgmp -o sqprime; ./sqprime "$1/residue/poly.txt" labelper.bin squares.bin' -- "$B" "$ROOT"
timed coefficient_module python "$C/action.py"
timed baseline python "$C/old_table.py" "$B" "$R/table.pkl.gz"
timed prime_local python "$ROOT/checks/elementary.py" "$B" "$R/squares.bin" "$R/table.pkl.gz"
timed mixed python "$C/mixed.py" "$B"
timed mellin python "$C/seed_fft.py" "$R/labels.gz" "$B/blocks.tsv" "$R/samples.gz"
timed sign_and_mass python "$C/positive.py" "$R/samples.gz" "$R/squares.bin" "$R/relations.json" "$R/table.pkl.gz"
timed second_mellin python "$C/checkfft.py" "$R/labels.gz" "$B/blocks.tsv" "$R/samples.gz"
timed collisions python "$C/collision.py" "$B" "$R/relations.json"
timed small_controls python "$C/controls.py" "$R/samples.gz" "$R/table.pkl.gz"
cmp "$R/results_projection.json" "$ROOT/expected/results_projection.json"
cmp "$R/results_positive.json" "$ROOT/expected/results_positive.json"
cmp "$R/results_codes.json" "$ROOT/expected/results_codes.json"
echo 'Replay complete.'
