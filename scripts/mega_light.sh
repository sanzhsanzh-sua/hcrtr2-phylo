#!/bin/bash
# Запуск MEGA 12 со светлой темой (иначе при Yaru-dark имена в Tree Explorer светло-серые на белом). 2026-12-02.
# Использование: scripts/mega_light.sh [файл.nwk|файл.fasta]
# Перед запуском закрыть все окна MEGA, иначе файл уйдёт в уже открытую копию с тёмной темой.
if pgrep -x mega >/dev/null; then echo "MEGA уже запущена — закройте её (или pkill -x mega) и повторите"; exit 1; fi
D=$(cd "$(dirname "$0")" && pwd)
GTK2_RC_FILES="$D/mega_light.gtkrc" GTK_THEME=Adwaita:light mega "$@" 2>/dev/null &
