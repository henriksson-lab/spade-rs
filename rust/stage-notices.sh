#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 1 || $# -gt 3 || -z ${1:-} ]]; then
    printf 'Usage: %s PREFIX [TARGET] [SUPPLEMENTAL_DIR]\n' "$0" >&2
    exit 2
fi

script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
repo=$(dirname -- "$script_dir")
destination=$1/share/spades/licenses
supplemental=${3:-}
if [[ $# -lt 3 && -d $script_dir/release-notices ]]; then
    supplemental=$script_dir/release-notices
fi
if [[ -n ${2:-} ]]; then
    target=$2
else
    target=$(rustc -vV | sed -n 's/^host: //p')
fi
if [[ -z $target ]]; then
    printf 'Could not determine the Rust host target.\n' >&2
    exit 2
fi
if [[ -n $supplemental && ! -d $supplemental ]]; then
    printf 'Supplemental notice directory does not exist: %s\n' "$supplemental" >&2
    exit 2
fi

metadata=$(cargo metadata --manifest-path "$script_dir/Cargo.toml" --format-version 1 \
    --locked --offline --all-features --filter-platform "$target")

warn_missing() {
    printf 'Missing notice: %s\n' "$1" >&2
}

copy_notice() {
    local source=$1 output=$2
    mkdir -p -- "$(dirname -- "$output")" || exit 1
    install -m 644 -- "$source" "$output" || exit 1
}

native_file() {
    if [[ -f $repo/$1 ]]; then
        copy_notice "$repo/$1" "$destination/native/$1"
    else
        warn_missing "$1"
    fi
}

native_comment() {
    local source=$1 first=$2 last=$3 output
    if [[ -f $repo/$source ]]; then
        output=$destination/native/$source.$first-$last.txt
        mkdir -p -- "$(dirname -- "$output")"
        sed -n "${first},${last}p" "$repo/$source" > "$output"
    else
        warn_missing "$source lines $first–$last"
    fi
}

copy_notice_files() {
    local directory=$1 output=$2 source name found=1
    for source in "$directory"/*; do
        [[ -f $source ]] || continue
        name=${source##*/}
        case "$name" in
            [Ll][Ii][Cc][Ee][Nn][SsCc][Ee]*|[Cc][Oo][Pp][Yy][Ii][Nn][Gg]*|\
            [Cc][Oo][Pp][Yy][Rr][Ii][Gg][Hh][Tt]*|[Nn][Oo][Tt][Ii][Cc][Ee]*|\
            [Uu][Nn][Ll][Ii][Cc][Ee][Nn][SsCc][Ee]*)
                copy_notice "$source" "$output/$name"
                found=0
                ;;
        esac
    done
    return "$found"
}

if [[ -n $supplemental && -f $supplemental/SOURCES.md ]]; then
    copy_notice "$supplemental/SOURCES.md" "$destination/SOURCES.md"
fi

for file in LICENSE GPLv2.txt src/bwa/LICENSE.txt include/sse2neon/LICENSE \
    src/spoa/LICENSE src/hmmer/LICENSE src/easel/LICENSE src/nlopt/COPYING src/zlib-ng/LICENSE.md \
    src/nlopt/{bobyqa,cobyla,esch,newuoa}/COPYRIGHT; do
    case "$file" in
        LICENSE|GPLv2.txt) native_file "spades/$file" ;;
        *) native_file "spades/ext/$file" ;;
    esac
done

for file in bntseq.c bwt.c bwtindex.c khash.h kseq.h ksort.h ksw.c kvec.h utils.c; do
    native_comment "spades/ext/src/bwa/$file" 1 24
done
for file in bntseq.h bwt.h utils.h; do
    native_comment "spades/ext/include/bwa/$file" 1 24
done
native_comment spades/ext/src/bwa/is.c 1 25
native_comment spades/ext/src/bwa/kbtree.h 1 26
native_comment spades/ext/include/boomphf/BooPHF.h 65 81
native_comment spades/ext/include/xxh/xxhash.h 1 34
native_comment spades/ext/src/nlopt/util/mt19937ar.c 1 48
native_comment spades/ext/src/ssw/ssw.c 1 36
native_comment spades/ext/include/ssw/ssw.h 1 9
native_comment spades/ext/include/sse2neon/sse2neon.h 4 49
native_comment spades/ext/src/spoa/src/simd_alignment_engine_dispatcher.cpp 1 1
native_comment spades/ext/src/spoa/src/simd_alignment_engine_implementation.hpp 1 1
native_comment spades/ext/src/spoa/include/spoa/architectures.hpp 1 1
native_comment spades/ext/src/hmmer/CMakeLists.txt 4 4
hmmer=$destination/native/spades/ext/src/hmmer
if [[ -f $hmmer/LICENSE && -f $hmmer/CMakeLists.txt.4-4.txt ]]; then
    hmmer_copyright=$(sed -n 's/^set(HMMER_COPYRIGHT "\([^"]*\)")$/\1/p' "$hmmer/CMakeLists.txt.4-4.txt")
    if [[ -n $hmmer_copyright ]]; then
        sed "s/@HMMER_COPYRIGHT@/$hmmer_copyright/" "$hmmer/LICENSE" > "$hmmer/LICENSE.rendered"
        mv -- "$hmmer/LICENSE.rendered" "$hmmer/LICENSE"
    else
        warn_missing 'HMMER_COPYRIGHT value for the HMMER license template'
    fi
fi
native_comment spades/ext/src/easel/easel.c 1484 1513
native_comment spades/ext/src/easel/easel.c 2090 2096
native_comment spades/ext/src/easel/esl_stats.c 395 399
native_comment spades/ext/src/easel/esl_rand64.c 1 30
native_comment spades/ext/src/easel/esl_regexp.c 444 465
native_comment spades/ext/src/easel/esl_sse.c 675 717
native_comment spades/ext/src/easel/esl_neon.c 713 755
for file in zeta erf beta digamma trigamma; do
    native_comment "spades/ext/include/boost/math/special_functions/$file.hpp" 1 4
done
native_comment spades/ext/include/boost/math/special_functions/gamma.hpp 1 8
native_comment spades/ext/include/boost/math/distributions/skew_normal.hpp 1 5
native_comment spades/ext/include/boost/math/distributions/normal.hpp 1 6

for component in edlib boophf gqf; do
    if [[ -z $supplemental ]] || ! copy_notice_files "$supplemental/native/$component" "$destination/native/$component"; then
        warn_missing "vendored $component upstream license (SUPPLEMENTAL_DIR/native/$component/)"
    fi
done

# Include resolved build dependencies and proc macros for the selected target.
jq -j '
    (.resolve.nodes | map(.id)) as $resolved
    | .packages[] | select(.source != null and (.id as $id | $resolved | index($id)))
    | .name, "\u0000", .version, "\u0000", .manifest_path, "\u0000", (.license_file // ""), "\u0000"
' <<< "$metadata" |
while IFS= read -r -d '' name && IFS= read -r -d '' version && \
    IFS= read -r -d '' manifest && IFS= read -r -d '' license_file; do
    package=$name-$version
    directory=$(dirname -- "$manifest")
    found=0
    if copy_notice_files "$directory" "$destination/cargo/$package"; then
        found=1
    fi
    if [[ -n $license_file ]]; then
        if [[ -f $directory/$license_file ]]; then
            case "/$license_file/" in
                //*|*/../*) license_output=${license_file##*/} ;;
                *) license_output=$license_file ;;
            esac
            copy_notice "$directory/$license_file" "$destination/cargo/$package/$license_output"
            found=1
        else
            warn_missing "Cargo package $package declares $license_file"
        fi
    fi
    if [[ -n $supplemental ]] && copy_notice_files "$supplemental/cargo/$package" "$destination/cargo/$package"; then
        found=1
    fi
    if [[ $found == 0 ]]; then
        warn_missing "Cargo package $package (SUPPLEMENTAL_DIR/cargo/$package/)"
    fi
    if [[ $name == ryu && -f $directory/LICENSE-BOOST ]]; then
        copy_notice "$directory/LICENSE-BOOST" "$destination/native/boost/LICENSE_1_0.txt"
    fi
done

if [[ ! -f $destination/native/boost/LICENSE_1_0.txt ]]; then
    warn_missing 'Boost Software License text (locked ryu LICENSE-BOOST)'
fi

rust_docs=$(rustc --print sysroot)/share/doc/rust
if [[ -f $rust_docs/COPYRIGHT-library.html ]]; then
    copy_notice "$rust_docs/COPYRIGHT-library.html" "$destination/rust/COPYRIGHT-library.html"
else
    warn_missing "$rust_docs/COPYRIGHT-library.html (exact Rust toolchain)"
fi
if [[ -d $rust_docs/licenses ]]; then
    for file in "$rust_docs/licenses"/*; do
        [[ -f $file ]] || continue
        copy_notice "$file" "$destination/rust/licenses/${file##*/}"
    done
else
    warn_missing "$rust_docs/licenses/ (exact Rust toolchain)"
fi
