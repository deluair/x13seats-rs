#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
if [[ -d .github/workflows ]] && [[ -n "$(find .github/workflows \( -name '*.yml' -o -name '*.yaml' \) -print)" ]]; then
    echo "Hosted workflows forbidden" >&2
    exit 1
fi
if git ls-files | grep -E '(^|/)(\.status|\.prompt\.txt|\.runner\.sh|\.run\.log|\.events\.jsonl|\.last\.md|.*\.DONE)$'; then
    echo "Tracked runner file" >&2
    exit 1
fi
cargo fmt --all --check
cargo clippy --locked --all-targets -- -D warnings
cargo test --release --locked
cargo build --release --locked --bins
clang -std=c11 -Wall -Wextra -Werror -O3 -ffp-contract=off benchmarks/reference.c -lm -o target/release/reference
export UV_CACHE_DIR="${UV_CACHE_DIR:-$PWD/target/uv}"
uv run --no-config --no-project --python 3.12 --with numpy --with scipy python benchmarks/check.py
