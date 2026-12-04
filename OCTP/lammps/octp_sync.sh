# Shared helper for OCTP LAMMPS build scripts (sourced, not executed).
#
# octp_sync [lammps_root]
#   Copies the OCTP sources (top-level *.cpp and *.h of $OCTP_DIR) into
#   <lammps_root>/src/ so the LAMMPS CMake build compiles them.
#   - A file is only copied when its content differs, so unchanged files are
#     not recompiled.
#   - Copied file names are recorded in <lammps_root>/src/.octp_synced. Files
#     listed there that no longer exist in $OCTP_DIR are removed from src/.
#   - A file in src/ that was not placed there by this function and differs
#     from the OCTP version is never overwritten (protects LAMMPS sources).

octp_sync() {
    local octp_default
    octp_default=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
    local octp_dir=${OCTP_DIR:-$octp_default}
    local root_default
    root_default=$(cd "$octp_dir/../.." && pwd)/lammps
    local root=${1:-${LAMMPS_DIR:-$root_default}}
    local src=$root/src
    local manifest=$src/.octp_synced
    local -A old=()
    local new=() f name

    if [[ ! -d $octp_dir ]]; then
        echo "ERROR: OCTP directory not found: $octp_dir" >&2
        return 1
    fi
    if [[ ! -d $src ]]; then
        echo "ERROR: LAMMPS src directory not found: $src" >&2
        return 1
    fi

    if [[ -f $manifest ]]; then
        while IFS= read -r name; do
            [[ -n $name ]] && old[$name]=1
        done < "$manifest"
    fi

    echo "Syncing OCTP sources from $octp_dir into $src"
    shopt -s nullglob
    for f in "$octp_dir"/*.cpp "$octp_dir"/*.h; do
        name=$(basename "$f")
        if ! cmp -s "$f" "$src/$name"; then
            if [[ -e $src/$name && -z ${old[$name]:-} ]]; then
                echo "ERROR: src/$name exists and is not an OCTP copy; refusing to overwrite" >&2
                return 1
            fi
            cp "$f" "$src/$name"
            echo "  updated $name"
        fi
        new+=("$name")
        unset "old[$name]"
    done
    shopt -u nullglob

    for name in "${!old[@]}"; do
        rm -f "$src/$name"
        echo "  removed $name (no longer in OCTP directory)"
    done

    printf '%s\n' "${new[@]}" > "$manifest"
}
