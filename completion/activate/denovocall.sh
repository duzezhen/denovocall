if [ -n "${BASH_VERSION:-}" ] && [ -r "${CONDA_PREFIX:-}/share/bash-completion/completions/denovocall" ]; then
    . "$CONDA_PREFIX/share/bash-completion/completions/denovocall"
fi
