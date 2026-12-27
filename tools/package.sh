#!/usr/bin/env bash
# Run from the project root with an installed release and a clean, unused destination.
set -euo pipefail
build=${1:-build}
stage=${2:-stage}
dest=${3:-dist}
if [[ -e "$dest" || -L "$dest" ]]; then
    printf 'Package destination already exists: %s\n' "$dest" >&2
    exit 1
fi
# Use a private directory directly under the project. Repacking an extracted
# source tree must not add a tmp/ entry to its verified inventory.
working=$(mktemp -d "$PWD/.my-lineage-package-XXXXXXXX")
shipping=
cleanup() {
    rm -rf -- "$working"
    if [[ -n "$shipping" ]]; then rm -rf -- "$shipping"; fi
}
trap cleanup EXIT
export TMPDIR="$working"
src=MY-Lineage-0.2.0-source
bin=MY-Lineage-0.2.0-linux-x86_64
mkdir -p "$working/$src/MY-Lineage-handoff/vendor" "$working/$bin/share/my-lineage"
cp -R CMakeLists.txt README.md docs include licenses src tests third_party tools "$working/$src/"
cp -R MY-Lineage-handoff/tests "$working/$src/MY-Lineage-handoff/"
cp MY-Lineage-handoff/vendor/delphy-mp-cpp.zip "$working/$src/MY-Lineage-handoff/vendor/"
cp -R "$stage/bin" "$working/$bin/"
cp -R "$stage/share/my-lineage/"{README.md,docs} "$working/$bin/"
cp -R "$stage/share/my-lineage/"{licenses,examples} "$working/$bin/share/my-lineage/"
"$build/package_check" "$working/$src" "$working/$bin"
# Keep partial archives private and publish only a verified pair. The last
# rename stays on the destination filesystem even for an external directory.
shipping=$(mktemp -d -- "$(dirname -- "$dest")/.my-lineage-dist-XXXXXXXX")
mkdir "$shipping/out"
for item in "$src" "$bin"; do
    tar -C "$working" --sort=name --format=gnu --mtime='2026-12-27 00:00:00 UTC' \
        --owner=0 --group=0 --numeric-owner -cf - "$item" | gzip -n -9 > "$shipping/out/$item.tar.gz"
done
(
    cd "$shipping/out"
    sha256sum "$src.tar.gz" > "$src.tar.gz.sha256"
    sha256sum "$bin.tar.gz" > "$bin.tar.gz.sha256"
    cat "$src.tar.gz.sha256" "$bin.tar.gz.sha256" > SHA256SUMS
    sha256sum -c SHA256SUMS
)
mv -nT -- "$shipping/out" "$dest"
if [[ -e "$shipping/out" ]]; then
    printf 'Refusing to overwrite package destination: %s\n' "$dest" >&2
    exit 1
fi
