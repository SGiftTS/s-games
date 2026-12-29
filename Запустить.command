#!/bin/zsh
set -eu
cd "$(dirname "$0")"
export PATH="/opt/homebrew/bin:/usr/local/bin:$PATH"
export PORT=41379
export HOST=127.0.0.1
echo 'Откройте http://127.0.0.1:41379/ в браузере. Для остановки нажмите Ctrl+C.'
exec node server.mjs
