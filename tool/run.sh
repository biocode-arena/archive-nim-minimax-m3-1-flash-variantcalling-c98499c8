#!/bin/sh
# KestrelCall runner: run.sh <reads.bam> <ref.fa> <out.vcf> <threads>
set -e
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
exec "$here/kestrelcall" "$1" "$2" "$3" "$4"
