#!/usr/bin/env bash
# package_release.sh TAG OUTPUT_DIR [REVISION]; CI uses HEAD to test before tagging.
set -euo pipefail
if [[ $# -lt 2 || $# -gt 3 || ! $1 =~ ^v[0-9]+(\.[0-9]+)+-r[0-9]+$ ]]; then
    echo "Usage: package_release.sh vX.Y-rN OUTPUT_DIR [REVISION]" >&2
    exit 2
fi
tag=$1
out=$2
commit=$(git rev-parse --verify "${3:-refs/tags/$tag}^{commit}")
version=$(git show "$commit:src/denovocall/program.py" | sed -n 's/^VERSION = "\([^"]*\)"$/\1/p')
if [[ v$version != "$tag" ]]; then
    echo "Tag $tag disagrees with program.VERSION '$version' in $commit" >&2
    exit 1
fi

mkdir -p "$out"
archive="denovocall-$tag-src.tar.gz"
git -c tar.umask=0022 archive --format=tar --prefix="denovocall-$tag/" "$commit" | gzip -n > "$out/$archive"
digest=$(sha256sum "$out/$archive")
sha256=${digest%% *}
git show "$commit:.github/bioconda/meta.yaml.in" |
    sed -e "s/@CONDA_VERSION@/${version/-r/_r}/g" -e "s/@SHA256@/$sha256/g" > "$out/meta.yaml"
git show "$commit:.github/bioconda/run_test.sh" > "$out/run_test.sh"
echo "$sha256  $archive"
