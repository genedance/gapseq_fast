#!/bin/bash
# Run gapseq doall on multiple genomes in parallel.
# usage: batch.sh -P workers [-K threads_per_genome] [-f outdir] [doall options] -- genome1 [genome2 ... | dir]

workers=1
baseout=.
threads=""

usage()
{
    echo "gapseq batch - run doall on multiple genomes in parallel"
    echo ""
    echo "Usage:"
    echo "  batch.sh -P <workers> [-K <threads per genome>] [-f outdir] [doall options] -- genome1.faa.gz [genome2.faa.gz ...]"
    echo "  A directory after -- is expanded to all *.faa, *.faa.gz, *.fasta, *.fasta.gz inside."
    echo "  Options before -- are passed through to doall.sh (e.g. -A diamond -t Bacteria -O)."
    echo "  Each genome gets its own output directory <outdir>/<genome_id>/ and a <outdir>/<genome_id>.log"
    echo ""
    echo "  -P  number of genomes processed in parallel (default: 1)"
    echo "  -K  threads per genome for alignment (default: doall default)"
    echo "  -f  base output directory (default: current directory)"
    exit 1
}

# manual parsing so that "--" survives: left = doall options, right = genome list
doall_opts=()
while [ $# -gt 0 ]; do
    case "$1" in
    -h|-\?) usage ;;
    -P) workers=$2; shift 2 ;;
    -K) threads="-K $2"; shift 2 ;;
    -f) baseout=$2; shift 2 ;;
    --) shift; break ;;
    *) doall_opts+=("$1"); shift ;;
    esac
done
files=()
for a in "$@"; do
    if true; then
        if [ -d "$a" ]; then
            for g in "$a"/*.faa "$a"/*.faa.gz "$a"/*.fasta "$a"/*.fasta.gz; do
                [ -s "$g" ] && files+=("$g")
            done
        elif [ -s "$a" ]; then
            files+=("$a")
        else
            echo "Skipping non-file argument: $a"
        fi
    fi
done
[ ${#files[@]} -eq 0 ] && { echo "No genome files found after --"; usage; }

dir=$(dirname "$(readlink -f "$0")")
mkdir -p "$baseout"

rc_all=0
for f in "${files[@]}"; do
    base=$(basename "$(readlink -f "$f")")
    id="${base%.*}"; [[ "$base" == *.gz ]] && id="${id%.*}"
    outdir="$baseout/$id"
    mkdir -p "$outdir"
    while [ "$(jobs -rp | wc -l)" -ge "$workers" ]; do sleep 1; done
    echo "Starting $id"
    "$dir/doall.sh" $threads "${doall_opts[@]}" -f "$outdir" "$f" > "$baseout/$id.log" 2>&1 &
done
wait
for f in "${files[@]}"; do
    base=$(basename "$(readlink -f "$f")")
    id="${base%.*}"; [[ "$base" == *.gz ]] && id="${id%.*}"
    if [ -s "$baseout/$id/$id.RDS" ]; then
        echo "OK    $id ($(grep 'Final growth rate' "$baseout/$id.log" | tail -1 | tr -s ' '))"
    else
        echo "FAIL  $id (see $baseout/$id.log)"; rc_all=1
    fi
done
exit $rc_all
