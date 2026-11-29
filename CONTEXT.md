# Контекст проекта OtsCalc2 (для продолжения работы)

Обновлено: 2026-11-29.

## Ветка

* Ветка: `feature/full-impedance-inverse`
* Основная ветка `main` не изменялась.
* Базовая точка: `0d71351 Baseline: Gradle build and current WIP before coupled-line solver`
* Коммиты:
  * `b091446` — блочные матрицы, кэш `Z`/`Y`, прямой решатель связанных линий
  * `ff18875` — интеграция в `Compute`, исправление матрицы влияния МПС
  * `b3620ef` — самопроверка нового и старого решателей

## Что сделано

1. Добавлен прямой решатель группы индуктивно связанных линий:
   * `ots/calc/BlockMatrix.kt` — операции с комплексными матрицами `m×m`;
   * `ots/calc/MatrixCache.kt` — уникальные матрицы `Z` и `Y` со ссылками
     из узлов/сегментов;
   * `ots/calc/CoupledMeshSolver.kt` — сборка `Z`, `Y`, блочная прогонка,
     токи линий и `Ignd`.
2. `Compute.callTracksUnionMesh` переключён на новый решатель.
   Старый алгоритм с `krlU` сохранён как резервный:
   `calc.setCoupledSolverEnabled(false)`.
3. `clU` (наведёнка от КС) входит в правую часть как `Y·E·dX`, поэтому
   перераспределяется по всем связанным контурам.
4. Исправлена ошибка `evalAXFind`: коэффициент `K[i][j]` теперь всегда
   считается как разность напряжений на обоих концах `j`-го МПС.
   Это была одна из главных причин расхождения по ОП.
5. Добавлена документация: `docs/coupled_solver.md`.
6. Добавлена самопроверка: `CoupledSolverCheck.kt`.

## Проверка

### С ОП

`ExampleReturnWire` против `Материалы/Сравнен Kotlin Comsol  двухпутн с ОП.xlsx`,
лист `k_1 iter`:

```text
max |ΔU| = 0.02 В
mean |ΔU| = 0.005 В
max относительная ошибка = 0.007 %
```

Старый код на этом же кейсе давал по ОП до ±30 %.

### Без ОП

`T6Test`, 2 пути, против `Материалы/Сравнен Kotlin Comsol  двухпутн с навед от КС.xlsx`:

```text
новый:  средняя относительная ошибка U1 ≈ 2.4 %, U2 ≈ 3.6 %
старый: U1 ≈ 2.7 %, U2 ≈ 3.6 %
```

При сетке Comsol (−1…51 км): U1 ≈ 1.7 %, U2 ≈ 2.6 %. Остаток связан с
различием геометрии/исходных данных T6Test и COMSOL, не с решателем.

### Самопроверка

```text
gradlew runMain -PmainClass=CoupledSolverCheckKt --offline
```

При нулевых взаимных сопротивлениях новый и старый решатели совпадают
до `10⁻¹²` для 1 и 2 линий.

## Команды

```text
gradlew compileKotlin --offline
gradlew runMain -PmainClass=ExampleReturnWireKt --offline
gradlew runMain -PmainClass=T6TestKt --offline
gradlew runMain -PmainClass=MainKt --offline
```

## Что дальше

* При необходимости — калибровка T6Test по COMSOL (исходные `iclU`/взаимные
  сопротивления/границы), чтобы уложиться в 1–2 % и без ОП.
* При необходимости — определение тока в узлах МПС/источников по правилу
  COMSOL (сейчас — полусумма соседних сегментов).
* Проверить на реальных длинных участках число уникальных матриц через
  `calc.coupledSolverInfo()`.

## Перенос на другой ПК

Репозиторий лежит на флэшке, но сессия OpenCode — в
`%USERPROFILE%\.local\share\opencode` (не на флэшке).

Надёжный вариант:

1. Запушить ветку `feature/full-impedance-inverse` в `origin`.
2. На другом ПК: `git fetch`, `git switch feature/full-impedance-inverse`.
3. Открыть этот файл и `docs/coupled_solver.md` в новой сессии OpenCode.
4. Запустить `gradlew compileKotlin --offline`.

Папка `Материалы/` в Git не входит (добавлена в `.gitignore`).
Если нужно перенести именно текущую сессию OpenCode, копировать
`%USERPROFILE%\.local\share\opencode` нужно только при закрытом OpenCode;
гарантий переноса нет из-за размера БД и привязки к путям/пользователю.
