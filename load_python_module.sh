# Sourced by setup.sh and run_cpu.slurm (not run directly).
#
# On Koa or another Lmod cluster, makes the `module` command available in a
# non-interactive shell and loads $PYTHON_MODULE. On a machine without Lmod it
# does nothing. Sets PYTHON_MODULE_LOADED=1 when the module was loaded.
#
# Why this is needed: `module` is a shell function defined by the login profile.
# `bash setup.sh` and Slurm batch shells start non-interactive, so the function is
# often missing even though Lmod is installed. Lmod exports LMOD_CMD (and the
# older Environment Modules exports MODULESHOME), which is enough to rebuild it.

PYTHON_MODULE="${PYTHON_MODULE:-lang/Python/3.13.5-GCCcore-14.3.0}"
PYTHON_MODULE_LOADED=0

_have_module() { type module >/dev/null 2>&1; }

if ! _have_module; then
    if [ -n "${LMOD_CMD:-}" ] && [ -x "${LMOD_CMD}" ]; then
        module() { eval "$("$LMOD_CMD" bash "$@")"; }
    else
        for _f in \
            "${LMOD_PKG:+$LMOD_PKG/init/bash}" \
            "${MODULESHOME:+$MODULESHOME/init/bash}" \
            /etc/profile.d/lmod.sh \
            /etc/profile.d/z00_lmod.sh \
            /etc/profile.d/modules.sh \
            /usr/share/lmod/lmod/init/bash \
            /opt/apps/lmod/lmod/init/bash \
            /usr/share/Modules/init/bash; do
            if [ -n "$_f" ] && [ -f "$_f" ]; then
                # shellcheck disable=SC1090
                source "$_f" >/dev/null 2>&1 || true
                _have_module && break
            fi
        done
        unset _f
    fi
fi

if _have_module; then
    echo ">> Loading module ${PYTHON_MODULE}"
    module purge >/dev/null 2>&1 || true
    if module load "${PYTHON_MODULE}"; then
        PYTHON_MODULE_LOADED=1
    else
        echo "!! Could not load ${PYTHON_MODULE}. List options with 'module avail lang/Python'" >&2
        echo "   and rerun with PYTHON_MODULE=<name>" >&2
    fi
fi
unset -f _have_module
