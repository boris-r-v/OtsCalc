# rtn-verification

Проверочный проект для расчётного ядра ОТС переменного тока.

Ядро подключается как Maven-зависимость
`ru.vniizht.asuterkortes.collab.usurt:rtn:v1.1.0-SNAPSHOT`;
его исходники здесь не хранятся и не редактируются. Все изменения
ядра вносятся в репозитории `asmisloff/rtn`.

## Сборка

Сначала установить ядро в локальный Maven-репозиторий:

```bash
mvn -f <путь-к-ядру>/pom.xml -DskipTests install
```

Ядро берётся из ветки `feature/full-impedance-inverse` репозитория
`asmisloff/rtn` (версия `v1.1.0-SNAPSHOT`). Старая экспериментальная
версия с пакетом `ots.*` заархивирована тегом `archive/experimental-ots`
и не является вторым ядром.

Затем:

```bash
mvn test
```

## Содержимое

- `src/test/kotlin/.../ComsolReturnWireTest.kt` — сравнение с COMSOL 5.6
  для двухпутного участка 25 кВ с обратными проводами и без них.
- `src/test/kotlin/.../ComsolSixTrackTest.kt` — сравнение с COMSOL 5.6
  для 6-путевого варианта 25 кВ на трёх сетках.
- `src/test/resources/comsol/*.csv` — выгрузки COMSOL.

## Правило

Если проверка выявила ошибку в ядре, исправление делается в
`asmisloff/rtn`, затем здесь обновляется версия зависимости `rtn.version`.
Копировать исходники ядра в этот проект нельзя.
