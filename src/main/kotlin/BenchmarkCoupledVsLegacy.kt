import java.io.OutputStream
import java.io.PrintStream
import java.util.Locale

/**
 * Сравнение скорости старого и нового решателей ОТС.
 *
 * Используется тот же пример, что и ExampleReturnWire:
 * двухпутный участок 25 кВ с обратным проводом, 441 узел, 4 линии, 21 МПС.
 *
 * Что измеряется:
 *  1. Инициализация Compute, включая построение матрицы влияния МПС K.
 *  2. Одна мгновенная схема (calcOts) после прогрева JIT.
 *  3. Оценка полного времени на 100 мгновенных схем.
 *
 * Вывод старого алгоритма (println на каждом шаге krlU) подавляется,
 * иначе измерялось бы время консольного ввода-вывода, а не расчёта.
 *
 * Запуск:
 *   gradlew runMain -PmainClass=BenchmarkCoupledVsLegacyKt --offline
 */
private fun median(values: List<Double>): Double {
    val sorted = values.sorted()
    val n = sorted.size
    return if (n % 2 == 1) sorted[n / 2] else 0.5 * (sorted[n / 2 - 1] + sorted[n / 2])
}

private fun measureInit(useCoupled: Boolean, repeats: Int = 3): Double {
    val times = ArrayList<Double>(repeats)
    repeat(repeats) {
        val t0 = System.nanoTime()
        val calc = buildReturnWireCase(useCoupledSolver = useCoupled)
        val t1 = System.nanoTime()
        check(calc.tracks.isNotEmpty())
        times.add((t1 - t0) / 1_000_000.0)
    }
    return median(times)
}

private fun measureScheme(useCoupled: Boolean, warmup: Int = 3, runs: Int = 20): Double {
    val calc = buildReturnWireCase(useCoupledSolver = useCoupled)
    repeat(warmup) {
        check(calc.calcOts()) { "Расчёт не сошёлся на прогреве" }
    }
    val times = ArrayList<Double>(runs)
    repeat(runs) {
        val t0 = System.nanoTime()
        val ok = calc.calcOts()
        val t1 = System.nanoTime()
        check(ok) { "Расчёт не сошёлся" }
        times.add((t1 - t0) / 1_000_000.0)
    }
    return median(times)
}

fun main() {
    val realOut = System.out
    val sink = PrintStream(OutputStream.nullOutputStream())
    var cacheInfo = ""
    val initOld: Double
    val initNew: Double
    val schemeOld: Double
    val schemeNew: Double

    System.setOut(sink)
    try {
        // Прогрев JIT и загрузки классов на обоих путях.
        buildReturnWireCase(useCoupledSolver = false).calcOts()
        buildReturnWireCase(useCoupledSolver = true).calcOts()

        initOld = measureInit(false)
        initNew = measureInit(true)
        schemeOld = measureScheme(false)
        schemeNew = measureScheme(true)

        val demo = buildReturnWireCase(useCoupledSolver = true)
        cacheInfo = demo.coupledSolverInfo()
    } finally {
        System.setOut(realOut)
        sink.close()
    }

    val fmt = "%.2f"
    println("=== Скорость расчёта ОТС: старый vs новый решатель ===")
    println("Пример: двухпутный участок 25 кВ с ОП, 441 узел, 4 линии, 21 МПС")
    println("JVM: ${System.getProperty("java.version")}, ОС: ${System.getProperty("os.name")}")
    println()
    println("Инициализация (включая матрицу влияния МПС K):")
    println("  старый: ${String.format(Locale.US, fmt, initOld)} мс")
    println("  новый:  ${String.format(Locale.US, fmt, initNew)} мс")
    println("  ускорение: ${String.format(Locale.US, "%.2f", initOld / initNew)}x")
    println()
    println("Одна мгновенная схема (медиана из 20, после прогрева):")
    println("  старый: ${String.format(Locale.US, fmt, schemeOld)} мс")
    println("  новый:  ${String.format(Locale.US, fmt, schemeNew)} мс")
    println("  ускорение: ${String.format(Locale.US, "%.2f", schemeOld / schemeNew)}x")
    println()
    val n = 100
    val totalOld = initOld + n * schemeOld
    val totalNew = initNew + n * schemeNew
    println("Оценка на $n мгновенных схем (инициализация + $n расчётов):")
    println("  старый: ${String.format(Locale.US, fmt, totalOld)} мс")
    println("  новый:  ${String.format(Locale.US, fmt, totalNew)} мс")
    println("  ускорение: ${String.format(Locale.US, "%.2f", totalOld / totalNew)}x")
    println()
    println("Кэш матриц нового решателя:")
    println("  $cacheInfo")
}
