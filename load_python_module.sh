# Sourced by setup.sh and run_cpu.slurm (not run directly).
#
# On Koa or another Lmod cluster, makes the `module` command available in a
# non-interactive shell and loads $PYTHON_MODULE. On a machine without Lmod it
# does nothing. Sets PYTHON_MODULE_LOADED=1 when the module was loaded.
#
# Why this is needed: `module` is a shell function defined by the login profile.
# `bash setup.sh` and Slurm batch shells start non-interactive, so the function is
# often missing even though Lmod is installed. We try, in order:
#   1. an exported LMOD_CMD or LMOD_DIR (Lmod's own binary),
#   2. Lmod / Environment Modules init files (LMOD_PKG, MODULESHOME, common paths),
#   3. the system login profile (/etc/profile, /etc/bashrc), as a login shell would,
#   4. Lmod binaries in common install locations.

PYTHON_MODULE="${PYTHON_MODULE:-lang/Python/3.13.5-GCCcore-14.3.0}"
PYTHON_MODULE_LOADED=0
MODULE_FOUND_VIA=""

_have_module() { type module >/dev/null 2>&1; }

_use_lmod_binary() {   # $1 = path to Lmod's libexec/lmod
    if [ -n "$1" ] && [ -x "$1" ]; then
        _LMOD_BIN="$1"
        module() { eval "$("$_LMOD_BIN" bash "$@")"; }
        # Lmod finds modules through MODULEPATH, normally set by the login profile
        if [ -z "${MODULEPATH:-}" ]; then
            for _mp in /etc/profile.d/00-modulepath.sh /etc/profile.d/modulepath.sh; do
                [ -f "$_mp" ] && _source_quietly "$_mp"
            done
            unset _mp
        fi
        MODULE_FOUND_VIA="$1"
        return 0
    fi
    return 1
}

_source_quietly() {    # source a profile file without letting it abort the caller
    local _opts="$-"
    set +eu
    # shellcheck disable=SC1090
    source "$1" >/dev/null 2>&1
    case "$_opts" in *e*) set -e ;; esac
    case "$_opts" in *u*) set -u ;; esac
    return 0
}

# Prefer a `module` we build from Lmod's binary ourselves. A function inherited from
# the login shell can be unusable here: it calls $LMOD_CMD, which is not always
# exported, and then "loads" a module without changing PATH.
_use_lmod_binary "${LMOD_CMD:-}" ||
_use_lmod_binary "${LMOD_DIR:+$LMOD_DIR/lmod}" ||
_use_lmod_binary /usr/share/lmod/lmod/libexec/lmod ||
_use_lmod_binary /opt/apps/lmod/lmod/libexec/lmod || true

if [ -z "$MODULE_FOUND_VIA" ] && _have_module; then
    MODULE_FOUND_VIA="inherited shell function"
fi

if ! _have_module; then
    for _f in \
        "${LMOD_PKG:+$LMOD_PKG/init/bash}" \
        "${MODULESHOME:+$MODULESHOME/init/bash}" \
        /etc/profile.d/lmod.sh \
        /etc/profile.d/z00_lmod.sh \
        /etc/profile.d/modules.sh \
        /usr/share/lmod/lmod/init/bash \
        /opt/apps/lmod/lmod/init/bash \
        /usr/share/Modules/init/bash \
        /etc/profile \
        /etc/bashrc \
        /etc/bash.bashrc; do
        if [ -n "$_f" ] && [ -f "$_f" ]; then
            _source_quietly "$_f"
            if _have_module; then MODULE_FOUND_VIA="$_f"; break; fi
        fi
    done
    unset _f
fi

if ! _have_module; then
    for _b in \
        /opt/apps/lmod/lmod/libexec/lmod \
        /opt/apps/lmod/*/libexec/lmod \
        /usr/share/lmod/lmod/libexec/lmod \
        /usr/share/lmod/*/libexec/lmod \
        /opt/ohpc/admin/lmod/lmod/libexec/lmod \
        /usr/local/lmod/lmod/libexec/lmod \
        /opt/lmod/lmod/libexec/lmod \
        /apps/lmod/lmod/libexec/lmod; do
        _use_lmod_binary "$_b" && break
    done
    unset _b
fi

if _have_module; then
    echo ">> Loading module ${PYTHON_MODULE} (module command from: ${MODULE_FOUND_VIA})"
    module purge >/dev/null 2>&1 || true
    if module load "${PYTHON_MODULE}"; then
        # Check the load actually put a working Python 3.10+ on PATH
        _py="$(command -v python3 2>/dev/null || true)"
        _ver="$( { [ -n "$_py" ] && "$_py" -c 'import sys; print(sys.version.split()[0]); sys.exit(sys.version_info < (3, 10))'; } 2>&1)" && _ok=1 || _ok=0
        if [ "$_ok" = 1 ]; then
            PYTHON_MODULE_LOADED=1
            echo ">> Module Python: ${_py} (${_ver})"
        else
            echo "!! '${PYTHON_MODULE}' loaded, but python3 is not a working Python 3.10+:" >&2
            echo "   python3 -> ${_py:-not on PATH}" >&2
            echo "   output:   ${_ver:-none}" >&2
            echo "   PATH=${PATH}" >&2
            echo "   LD_LIBRARY_PATH=${LD_LIBRARY_PATH:-}" >&2
            echo "   loaded:   $(module -t list 2>&1 | tr '\n' ' ')" >&2
        fi
        unset _py _ver _ok
    else
        echo "!! Could not load ${PYTHON_MODULE}. List options with 'module avail lang/Python'" >&2
        echo "   and rerun with PYTHON_MODULE=<name>" >&2
    fi
else
    # Only worth reporting on a machine that looks like it has modules
    if [ -n "${LMOD_CMD:-}${MODULESHOME:-}" ] || [ -d /usr/share/lmod ] || [ -d /opt/apps/lmod ]; then
        echo "!! Lmod seems installed but its 'module' command could not be set up." >&2
        echo "   LMOD_CMD='${LMOD_CMD:-}' MODULESHOME='${MODULESHOME:-}' MODULEPATH set: $([ -n "${MODULEPATH:-}" ] && echo yes || echo no)" >&2
    fi
fi
unset -f _have_module _use_lmod_binary _source_quietly
