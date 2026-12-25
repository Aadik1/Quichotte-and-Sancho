#!/usr/bin/env bash
#==============================================================================
# tests/pade/run_pade_tests.sh  --  regression tests for pade = T (src/pade_obs.f90)
#
# Usage:  bash tests/pade/run_pade_tests.sh /full/path/to/bin/quichotte.x
#         (or: make test-pade)
#
# Each case runs in a fresh temporary folder; the case folders are never written.
#
#   order2_pade  4-site helix, order 2, U = 0.8, xi in [0, 0.5], 21 samples.
#                reference/pade_driver.dat is the output of the external
#                driver (pade_driver.sh + pade_post.x), i.e. 21 separate runs
#                of the unmodified code with U_int = xi*0.8.
#                reference/samples_driver.dat holds the currents of those runs.
#                PASS if the in-code samples (pade_samples.dat) equal those
#                runs, and the full-U run equals the driver's direct run.
#                The difference in the Pade columns is printed for
#                information only: the fit amplifies tiny sample differences
#                (round-off, other compiler/BLAS) by a large factor, so it is
#                not a portable pass/fail test.
#   U0_pade      same input with U = 0. Every sample is the non-interacting
#                current, so Taylor(1) and every Pade(1) must equal the direct
#                current (tolerance 1e-12 + 1e-10*|J|).
#   siteU_pade   site-dependent U (hubbard_file 0.8 0.6 0.6 0.8), xi in [0, 1].
#                The xi = 1 samples must equal a run of the unmodified code
#                (reference/Volt_Current_full.dat), and the xi = 0.5 samples a
#                run of the unmodified code with every U halved
#                (reference/Volt_Current_half.dat).
#
# Current tolerance where references come from another run: the same as
# tests/run_tests.f90,  |new - ref| <= 1e-6 + 1e-5*|ref|.
#==============================================================================
set -u
QX=${1:?usage: run_pade_tests.sh /full/path/to/quichotte.x}
HERE=$(cd "$(dirname "$0")" && pwd)
WORK=$(mktemp -d)
npass=0; nfail=0

result() {   # result <case> <0 = pass> <message>
   if [ "$2" -eq 0 ]; then echo "PASS  $1   $3"; npass=$((npass + 1))
   else echo "FAIL  $1   $3"; nfail=$((nfail + 1)); fi
}

run_case() {   # run_case <case>  -> runs in $WORK/<case>, returns the exit code
   mkdir -p "$WORK/$1"
   cp "$HERE/$1"/*.dat "$WORK/$1/"
   (cd "$WORK/$1" && "$QX" > log.txt 2>&1)
}

#...max |a-b| over columns of two files (data lines only) and whether all are within tolerance
#   compare <fileA> <colsA> <fileB> <colsB> <tol_abs> <tol_rel>   (cols as "3,9")
compare() {
   awk -v ca="$2" -v cb="$4" -v ta="$5" -v tr="$6" '
      FNR == NR { if ($1 !~ /^#/ && NF) { n++; line[n] = $0 }; next }
      $1 ~ /^#/ || !NF { next }
      { m++; split(line[m], A); split(ca, ia, ","); split(cb, ib, ",")
        for (k in ia) { a = A[ia[k]]; b = $(ib[k]); d = a - b; if (d < 0) d = -d
                        if (d > worst) worst = d
                        r = b < 0 ? -b : b; if (d > ta + tr * r) bad = 1 } }
      END { if (m != n || m == 0) bad = 1; printf "%d %.2e\n", bad, worst }' "$1" "$3"
}

#------------------------------------------------------------------- order2_pade
c=order2_pade
run_case $c; ex=$?
if [ $ex -ne 0 ]; then result $c 1 "exit code $ex"; else
   read bad worst < <(compare "$WORK/$c/pade.dat" 3,9 "$HERE/$c/reference/pade_driver.dat" 3,9 1e-6 1e-5)
   result $c "$bad" "full-U run vs driver: max |dJ| = $worst"
   #...samples: J at every xi and V vs the driver's separate runs (same row order)
   read bad worst < <(compare "$WORK/$c/pade_samples.dat" 1,2,3,4,5 "$HERE/$c/reference/samples_driver.dat" 1,2,3,4,5 1e-6 1e-5)
   result $c "$bad" "all 105 samples vs separate runs of the unmodified code: max |diff| = $worst"
   read bad worst < <(compare "$WORK/$c/pade.dat" 5,6,7,8,10,11,12,13 "$HERE/$c/reference/pade_driver.dat" 5,6,7,8,10,11,12,13 0 0)
   echo "      info: Taylor/Pade columns vs driver: max |dJ| = $worst"
fi

#------------------------------------------------------------------- U0_pade
c=U0_pade
run_case $c; ex=$?
if [ $ex -ne 0 ]; then result $c 1 "exit code $ex"; else
   read bad worst < <(compare "$WORK/$c/pade.dat" 5,6,7,8 "$WORK/$c/pade.dat" 3,3,3,3 1e-12 1e-10)
   result $c "$bad" "J_up Taylor/Pade(1) vs direct: max |dJ| = $worst"
   read bad worst < <(compare "$WORK/$c/pade.dat" 10,11,12,13 "$WORK/$c/pade.dat" 9,9,9,9 1e-12 1e-10)
   result $c "$bad" "J_down Taylor/Pade(1) vs direct: max |dJ| = $worst"
fi

#------------------------------------------------------------------- siteU_pade
c=siteU_pade
run_case $c; ex=$?
if [ $ex -ne 0 ]; then result $c 1 "exit code $ex"; else
   awk '$1 !~ /^#/ && $1 + 0 == 1.0' "$WORK/$c/pade_samples.dat" > "$WORK/$c/xi1.dat"
   awk '$1 !~ /^#/ && $1 + 0 == 0.5' "$WORK/$c/pade_samples.dat" > "$WORK/$c/xi05.dat"
   read bad worst < <(compare "$WORK/$c/xi1.dat" 3,4 "$HERE/$c/reference/Volt_Current_full.dat" 2,3 1e-6 1e-5)
   result $c "$bad" "xi = 1 samples vs unmodified code: max |dJ| = $worst"
   read bad worst < <(compare "$WORK/$c/xi05.dat" 3,4 "$HERE/$c/reference/Volt_Current_half.dat" 2,3 1e-6 1e-5)
   result $c "$bad" "xi = 0.5 samples vs unmodified code with U halved: max |dJ| = $worst"
fi

echo "----------------------------------------"
echo "$npass passed, $nfail failed   (work folder: $WORK)"
[ $nfail -eq 0 ]
