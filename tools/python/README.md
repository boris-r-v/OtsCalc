# Вспомогательная анимация ОТС

Скрипт `animate_ots.py` строит анимацию мгновенных схем участка ОТС:
сверху — ток в рельсах, снизу — напряжение рельс-земля вдоль пути.
Токи ФОТ показаны вниз от нуля, ток ЭПС — вверх, поэтому видно, как ток
поезда делится между соседними ФОТ.

Скрипт не входит в расчётный проект и используется только для визуальной
проверки. Данные выгружает `HistoryProcessingCheckKt`.

## Запуск

Сначала выполните проверку движения ЭПС:

```powershell
.\gradlew.bat runMain -PmainClass=HistoryProcessingCheckKt --offline
```

Она создаст:

- `build/ac_movement/snapshots.csv` — `U` и `I` вдоль пути для каждого кадра;
- `build/ac_movement/sources.csv` — положение и ток ЭПС, токи ФОТ.

Затем постройте анимацию:

```powershell
python tools/python/animate_ots.py
```

Результат по умолчанию: `build/ac_movement/ac_movement.gif`.

Полезные параметры:

```powershell
python tools/python/animate_ots.py --fps 15 --stride 2
python tools/python/animate_ots.py --input build/ac_movement/snapshots.csv --output build/ac_movement/ac_movement.mp4
```

Для MP4 нужен `ffmpeg`; если его нет, скрипт сохранит GIF.

Требуются пакеты `matplotlib`, `numpy` и `Pillow`.
