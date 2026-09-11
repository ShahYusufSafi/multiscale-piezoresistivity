source /etc/profile.d/modules.sh 2>/dev/null || true
module load python/3.12.8-gcc-12.2.0-4y5tbpr
source /gpfs/data/fs72870/shah_soap/venvs/thesis/bin/activate

for d in eps_*/; do
(
    cd "$d" || exit
    if [ ! -f FORCE_SETS ]; then echo "SKIP (no FORCE_SETS) $d"; exit 0; fi

    phonopy --fc-symmetry -c POSCAR.relaxed band.conf
    phonopy-bandplot --gnuplot band.yaml > band.dat

    echo "=== $d ==="
    ls -l band.yaml band.dat
    awk 'NF==2 && $2<-0.05 {c++} END{print "  imaginary modes:", c+0}' band.dat
)
done
