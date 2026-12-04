# Shared helper for OCTP LAMMPS build scripts (sourced, not executed).
#
# octp_sync [lammps_root]
#   Copies the OCTP sources ($OCTP_DIR/src/*.cpp and *.h) into
#   <lammps_root>/src/ so the LAMMPS CMake build compiles them, and copies
#   OCTP documentation ($OCTP_DIR/doc/*.rst) into <lammps_root>/doc/src/ if
#   <lammps_root>/doc/src exists.
#   - A file is only copied when its content differs, so unchanged files are
#     not recompiled.
#   - Copied file names are recorded in .octp_synced inside each destination
#     directory. Files listed there that no longer exist in the OCTP directory
#     are removed from the destination directory.
#   - A destination file that was not placed there by this function and differs
#     from the OCTP version is never overwritten (protects LAMMPS files).

_octp_sync_dir() {
    local label=$1
    local dst=$2
    shift 2
    local manifest=$dst/.octp_synced
    local -A old=()
    local new=() f name

    if [[ -f $manifest ]]; then
        while IFS= read -r name; do
            if [[ -n $name ]]; then
                old[$name]=1
            fi
        done < "$manifest"
    fi

    for f in "$@"; do
        name=$(basename "$f")
        if ! cmp -s "$f" "$dst/$name"; then
            if [[ ( -e $dst/$name || -L $dst/$name ) && -z ${old[$name]:-} ]]; then
                echo "ERROR: $label/$name exists and is not an OCTP copy; refusing to overwrite" >&2
                return 1
            fi
            cp "$f" "$dst/$name"
            echo "  updated $name"
        fi
        new+=("$name")
        unset "old[$name]"
    done

    if (( ${#old[@]} > 0 )); then
        for name in "${!old[@]}"; do
            rm -f "$dst/$name"
            echo "  removed $name (no longer in OCTP directory)"
        done
    fi

    if (( ${#new[@]} > 0 )); then
        printf '%s\n' "${new[@]}" > "$manifest"
    else
        : > "$manifest"
    fi
}

octp_sync() {
    local octp_default
    octp_default=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
    local octp_dir=${OCTP_DIR:-$octp_default}
    local octp_src=$octp_dir/src
    local octp_doc=$octp_dir/doc
    local root_default
    root_default=$(cd "$octp_dir/../.." && pwd)/lammps
    local root=${1:-${LAMMPS_DIR:-$root_default}}
    local src=$root/src
    local doc_src=$root/doc/src

    if [[ ! -d $octp_dir ]]; then
        echo "ERROR: OCTP directory not found: $octp_dir" >&2
        return 1
    fi
    if [[ ! -d $octp_src ]]; then
        echo "ERROR: OCTP src directory not found: $octp_src" >&2
        return 1
    fi
    if [[ ! -d $src ]]; then
        echo "ERROR: LAMMPS src directory not found: $src" >&2
        return 1
    fi

    local nullglob_was_set=0
    if shopt -q nullglob; then
        nullglob_was_set=1
    fi
    shopt -s nullglob
    local src_files=("$octp_src"/*.cpp "$octp_src"/*.h)
    local doc_files=("$octp_doc"/*.rst)
    if (( ! nullglob_was_set )); then
        shopt -u nullglob
    fi

    echo "Syncing OCTP sources from $octp_src into $src"
    _octp_sync_dir "src" "$src" ${src_files[@]+"${src_files[@]}"} || return 1

    if [[ -d $doc_src && ( -d $octp_doc || -f $doc_src/.octp_synced ) ]]; then
        echo "Syncing OCTP docs from $octp_doc into $doc_src"
        _octp_sync_dir "doc/src" "$doc_src" ${doc_files[@]+"${doc_files[@]}"} || return 1
    fi
}

octp_unsync() {
    local octp_default
    octp_default=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
    local root_default
    root_default=$(cd "$octp_default/../.." && pwd)/lammps
    local root=${1:-${LAMMPS_DIR:-$root_default}}

    for dst in "$root/src" "$root/doc/src"; do
        if [[ -f "$dst/.octp_synced" ]]; then
            while IFS= read -r name; do
                [[ -n $name ]] && rm -f "$dst/$name"
            done < "$dst/.octp_synced"
            rm -f "$dst/.octp_synced"
        fi
    done
}

if [[ "${BASH_SOURCE[0]}" == "$0" ]]; then
    set -euo pipefail
    if [[ "${1:-}" == "--unsync" ]]; then
        shift
        octp_unsync "$@"
    else
        octp_sync "$@"
    fi
fi
