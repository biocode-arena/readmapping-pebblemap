#!/bin/sh
# Usage: run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
if [ ! -x "$HERE/bin/nbmap" ]; then
  sh "$HERE/build.sh"
fi
exec "$HERE/bin/nbmap" "$1" "$2" "$3" "$4"
