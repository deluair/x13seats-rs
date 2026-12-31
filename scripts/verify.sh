#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
if [[ -d .github/workflows ]] && [[ -n "$(find .github/workflows \( -name '*.yml' -o -name '*.yaml' \) -print)" ]]; then
    echo "Hosted workflows forbidden" >&2
    exit 1
fi
if git ls-files | grep -E '(^|/)(\.status|\.prompt\.txt|\.runner\.sh|\.events\.jsonl|\.last\.md|.*\.DONE|.*\.log|.*\.dta|target/.*|__pycache__/.*)$'; then
    echo "Tracked runner or build file" >&2
    exit 1
fi
for path in .status .prompt.txt .runner.sh .run.log .events.jsonl .last.md probe.DONE target/probe __pycache__/probe probe.log probe.dta; do
    git check-ignore --quiet "$path" || { echo "Missing ignore rule for $path" >&2; exit 1; }
done
export RUSTFLAGS="-C target-cpu=native"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cargo fmt --all --check
cargo clippy --locked --all-targets -- -D warnings
cargo test --release --locked
cargo build --release --locked --bins
case "$(uname -m)" in
    arm64|aarch64) cpu=-mcpu=native ;;
    *) cpu=-march=native ;;
esac
export CFLAGS="-std=c11 -Wall -Wextra -Werror -O3 $cpu"
clang $CFLAGS benchmarks/reference.c -lm -o target/release/reference
python="${PYTHON:-/tmp/sota-venv/bin/python}"
if [[ ! -x "$python" ]]; then python=python3; fi
"$python" benchmarks/check.py "$@"
