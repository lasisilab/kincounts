#!/usr/bin/env bash
# Build the Demographic Research replication package.
#
# Usage (from anywhere in the repository):
#   bash replication/build_zip.sh
#
# Output, in replication/dist/:
#   kincounts_replication.zip   the archive to upload
#   readme.txt                  the same readme, to upload alongside the zip
#
# The archive contains the readme, the analysis code, the processed
# (aggregate) IPUMS data and the expected outputs, in the folder layout the
# notebooks expect. Raw IPUMS microdata, the website, the simulator app and
# the repository's README.md files are deliberately left out.

set -euo pipefail

root="$(git -C "$(dirname "$0")" rev-parse --show-toplevel)"
cd "$root"

name="kincounts_replication"
dist="replication/dist"

files=(
  replication/readme.txt
  renv-setup.R
  analysis/preprocess.qmd
  analysis/fert_model.qmd
  analysis/simulate_relatives.qmd
  analysis/fert_sibling.qmd
  data/processed/*.csv
  output/*.csv
  output/census_fertility_sibling_pmf.pdf
  output/mean_fertility_sibling_across_years.pdf
  output/fertility_sibling_model_fit_pmf.pdf
  output/relative_count_distributions.pdf
  output/relative_count_pmfs.pdf
  output/validation_1950_pmf.pdf
  output/cohort_trajectory.pdf
  output/pmf_sibling_counts.png
)

# Every listed file must exist.
missing=0
for f in "${files[@]}"; do
  if [[ ! -f "$f" ]]; then
    echo "Missing: $f" >&2
    missing=1
  fi
done
if (( missing )); then
  echo "Stopping: files listed above are missing." >&2
  exit 1
fi

# The package must hold the seeded simulation (see analysis/simulate_relatives.qmd).
if ! grep -q "set.seed(12345)" analysis/simulate_relatives.qmd; then
  echo "Stopping: analysis/simulate_relatives.qmd has no set.seed(12345)." >&2
  echo "Build from a branch that includes the seed commit." >&2
  exit 1
fi

# Uncommitted changes would make the zip differ from the repository.
if [[ -n "$(git status --porcelain -- "${files[@]}")" ]]; then
  echo "Warning: some packaged files have uncommitted changes." >&2
fi

# Placeholders still to fill in.
todos=$(grep -c "TODO" replication/readme.txt || true)
if (( todos > 0 )); then
  echo "Warning: readme.txt still has $todos line(s) marked TODO." >&2
fi

# Assemble in a temporary folder so the zip has a single top-level folder.
stage="$(mktemp -d)"
trap 'rm -rf "$stage"' EXIT
pkg="$stage/$name"
mkdir -p "$pkg"

for f in "${files[@]}"; do
  if [[ "$f" == replication/readme.txt ]]; then
    cp "$f" "$pkg/readme.txt"
  else
    mkdir -p "$pkg/$(dirname "$f")"
    cp "$f" "$pkg/$f"
  fi
done

mkdir -p "$dist"
rm -f "$dist/$name.zip"
# Use zip if available; otherwise Windows' built-in tar, which writes zip
# files with -a (Git Bash on Windows has no zip).
if command -v zip >/dev/null 2>&1; then
  (cd "$stage" && zip -qrX "$name.zip" "$name")
elif [[ -x /c/Windows/System32/tar.exe ]]; then
  (cd "$stage" && /c/Windows/System32/tar.exe -a -cf "$name.zip" "$name")
else
  echo "Stopping: neither zip nor Windows tar.exe was found." >&2
  exit 1
fi
mv "$stage/$name.zip" "$dist/$name.zip"
cp replication/readme.txt "$dist/readme.txt"

echo "Built $dist/$name.zip ($(du -h "$dist/$name.zip" | cut -f1), $(find "$pkg" -type f | wc -l | tr -d ' ') files)"
echo "Upload it together with $dist/readme.txt"
