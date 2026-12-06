if [ -n "${BASH_VERSION:-}" ]; then
    complete -r denovocall 2>/dev/null || :
    unset -f _denovocall_complete
fi
