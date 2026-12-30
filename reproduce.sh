#!/usr/bin/env bash
# Run from a clean copy of the v1.1.0 repository. This script never installs dependencies.
set -euo pipefail
cd "$(dirname "$0")"
base=https://github.com/DrMelon-Fudan/sci-complement-spatial/releases/download/v1.1.0
dest="${1:-replay}"
case "$dest" in -*) echo "Use a directory name that does not start with a dash." >&2; exit 1;; esac
if [[ -e "$dest" || -L "$dest" ]]; then
  echo "Choose a new output directory. The requested path already exists." >&2
  exit 1
fi
export PYTHON="${PYTHON:-python3}"
for cmd in "$PYTHON" Rscript pdftoppm unzip; do command -v "$cmd" >/dev/null || { echo "Missing $cmd" >&2; exit 1; }; done
if command -v sha256sum >/dev/null; then
  check=(sha256sum -c)
else
  check=(shasum -a 256 -c)
fi
for name in S1_Code.zip S1_Dataset.zip; do
  if [[ ! -f "$name" ]]; then
    echo "Downloading $name"
    curl --proto '=https' --proto-redir '=https' -fL --retry 3 -o "$name.part" "$base/$name"
    mv "$name.part" "$name"
  fi
done
"${check[@]}" SHA256SUMS
mkdir "$dest"
unzip -q S1_Code.zip -d "$dest/code"
unzip -q S1_Dataset.zip -d "$dest/dataset"
(cd "$dest/code" && "${check[@]}" SHA256_initial.txt > ../input-checks.txt)
bash "$dest/code/run_analysis.sh"
"$PYTHON" verify.py --code "$dest/code" --dataset "$dest/dataset"
