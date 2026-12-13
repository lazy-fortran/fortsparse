#!/usr/bin/env bash
# Download the corpus.tsv matrices from the SuiteSparse Matrix Collection into
# DIR as DIR/<name>.mtx and verify each against its pinned SHA256.
# Usage: test-cmake/corpus/fetch_corpus.sh DIR
set -euo pipefail
dir=${1:?usage: fetch_corpus.sh DIR}
mkdir -p "$dir"
sha256='shasum -a 256'
command -v shasum > /dev/null || sha256=sha256sum
here=$(cd "$(dirname "$0")" && pwd)
grep -v '^#' "$here/corpus.tsv" | while IFS=$'\t' read -r matrix sha _; do
    name=${matrix#*/}
    if [ ! -f "$dir/$name.mtx" ]; then
        tmp=$(mktemp -d)
        curl -sSfL -o "$tmp/$name.tar.gz" "https://sparse.tamu.edu/MM/$matrix.tar.gz"
        tar -xzf "$tmp/$name.tar.gz" -C "$tmp"
        mv "$tmp/$name/$name.mtx" "$dir/$name.mtx"
        rm -rf "$tmp"
    fi
    echo "$sha  $dir/$name.mtx" | $sha256 -c - > /dev/null
done
