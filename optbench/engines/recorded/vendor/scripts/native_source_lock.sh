#!/usr/bin/env bash
# Readers share immutable source; staging and compilation require sole access.
case ${gpr_source_lock_mode:-exclusive} in
    shared) gpr_source_lock_flag=-s ;;
    exclusive) gpr_source_lock_flag=-x ;;
    *) printf 'Invalid native source lock mode: %s\n' "$gpr_source_lock_mode" >&2; return 2 ;;
esac
mkdir -p "${GPR_SOURCE_ROOT:?}"
gpr_source_lock_path=$(realpath "$GPR_SOURCE_ROOT/.native-build.lock")
if [[ -z ${GPR_NATIVE_SOURCE_LOCK_FD:-} ]] ||
   [[ $(readlink "/proc/$BASHPID/fd/$GPR_NATIVE_SOURCE_LOCK_FD") != "$gpr_source_lock_path" ]]; then
    # NFS implements shared flock locks as read locks on this descriptor.
    exec {GPR_NATIVE_SOURCE_LOCK_FD}<>"$gpr_source_lock_path"
    flock "$gpr_source_lock_flag" "$GPR_NATIVE_SOURCE_LOCK_FD"
    export GPR_NATIVE_SOURCE_LOCK_FD
    export GPR_NATIVE_SOURCE_LOCK_MODE=${gpr_source_lock_mode:-exclusive}
elif [[ "$gpr_source_lock_flag" == -x && ${GPR_NATIVE_SOURCE_LOCK_MODE:-exclusive} == shared ]]; then
    # Upgrading an inherited lock can release protection for other readers
    # that share its open file description.
    printf 'Cannot stage or build inside a read-only native source operation\n' >&2
    return 2
fi
# A reader inheriting an exclusive lock must retain its parent's protection.
unset gpr_source_lock_path gpr_source_lock_flag
