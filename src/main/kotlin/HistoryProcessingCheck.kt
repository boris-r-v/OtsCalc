import ots.calc.Compute
import ots.complex.Complex
import ots.statistic.Data
import ots.statistic.MoveImitator
import ots.statistic.TrackStat
import java.io.File
import java.io.OutputStream
import java.io.PrintStream
import kotlin.math.abs
import kotlin.math.max
import kotlin.math.pow
import kotlin.math.sqrt

/**
 * Проверка имитации нескольких мгновенных схем:
 * MoveImitator -> Track.histU/histI -> TrackStat/Data.
 *
 * Запуск:
 *   gradlew runMain -PmainClass=HistoryProcessingCheckKt --offline
 */
private fun <T> quietly(block: () -> T): T {
    val realOut = System.out
    val sink = PrintStream(OutputStream.nullOutputStream())
    System.setOut(sink)
    try {
        return block()
    } finally {
        System.setOut(realOut)
        sink.close()
    }
}

private fun assertClose(label: String, actual: Double, expected: Double, tol: Double = 1e-9) {
    check(abs(actual - expected) <= tol) {
        "$label: получено $actual, ожидалось $expected (допуск $tol)"
    }
}

private fun maxAbsDiff(a: Array<Complex>, b: Array<Complex>): Double {
    require(a.size == b.size)
    var d = 0.0
    for (i in a.indices) d = max(d, (a[i] - b[i]).mod)
    return d
}

private fun rmsOracle(values: List<Complex>, window: Int): Double {
    var rms = 0.0
    for (i in 0 until window) rms += values[i].mod.pow(2.0)
    var maxRms = rms
    for (i in window until values.size) {
        rms = rms - values[i - window].mod.pow(2.0) + values[i].mod.pow(2.0)
        maxRms = max(maxRms, rms)
    }
    return sqrt(maxRms / window)
}

fun main() {
    println("Проверка истории и обработки нескольких мгновенных схем")
    val ticks = 20
    val dEps = 0.1

    val calc = quietly {
        val c = buildReturnWireCase(useCoupledSolver = true)
        check(c.calcOts()) { "Начальный расчёт не сошёлся" }
        c
    }
    val epsRefs = calc.tracks.map { it.eps }.toTypedArray()
    val initial = epsRefs.map { arr -> arr.map { it.point } }
    val imit = MoveImitator(calc, epsRefs, dEps)

    // Первый calcOts уже дал одну запись; tic() добавляет ещё ticks.
    check(calc.tracks.all { it.histU[0].size == 1 })
    quietly {
        for (step in 1..ticks) {
            check(imit.tic()) { "tic() не выполнил расчёт на шаге $step" }
            for (t in calc.tracks.indices) {
                val track = calc.tracks[t]
                check(track.histU[0].size == step + 1) {
                    "histU пути ${track.name}: ${track.histU[0].size}, шаг $step"
                }
                check(track.histI[0].size == step + 1) {
                    "histI пути ${track.name}: ${track.histI[0].size}, шаг $step"
                }
                for (node in track.U.indices) {
                    assertClose(
                        "histU[${track.name}][$node].last",
                        (track.histU[node].last() - track.U[node]).mod,
                        0.0
                    )
                    assertClose(
                        "histI[${track.name}][$node].last",
                        (track.histI[node].last() - track.I[node]).mod,
                        0.0
                    )
                }
            }
        }
    }

    val expectedTicks = ticks + 1
    check(calc.tracks.all { it.histU[0].size == expectedTicks })
    check(calc.tracks.all { it.histI[0].size == expectedTicks })

    // Проверка перемещения: за ticks шагов поезд проходит ticks*dEps (без перехода через границу).
    for (t in epsRefs.indices) {
        epsRefs[t].forEachIndexed { i, train ->
            val expected = initial[t][i] + ticks * dEps
            assertClose("позиция ЭПС T$t[$i]", train.point, expected, 1e-9)
        }
    }
    println("  история (${expectedTicks} схем) и перемещение ЭПС: OK")

    // Проверка статистики по истории в выбранном узле.
    val track = calc.tracks[0]
    val node = 70 // x = 15 км на сетке 8...52 с шагом 0.1
    val stat = TrackStat(track, 5)
    val uHist = track.histU[node]
    val iHist = track.histI[node]

    val expectedMaxU = uHist.maxOf { it.mod }
    val expectedMinU = uHist.minOf { it.mod }
    val expectedAvrU = uHist.sumOf { it.mod } / uHist.size
    val expectedPosAvrU = uHist.sumOf { if (it.mod > 0) it.mod else 0.0 } / uHist.size
    val expectedSko = sqrt(uHist.sumOf { (expectedAvrU - it.mod).pow(2.0) } / uHist.size)
    val expectedExContact = 100.0 * uHist.count { it.mod > 150.0 } / uHist.size
    val expectedMaxI = iHist.maxOf { it.mod }
    val expectedRmsI = rmsOracle(iHist, 5)

    assertClose("maxU[$node]", stat.maxU[node], expectedMaxU)
    assertClose("minU[$node]", stat.minU[node], expectedMinU)
    assertClose("avrU[$node]", stat.avrU[node], expectedAvrU)
    assertClose("posAvrU[$node]", stat.posAvrU[node], expectedPosAvrU)
    assertClose("skoU[$node]", stat.skoU[node], expectedSko)
    assertClose("exContactU[$node]", stat.exContactU[node], expectedExContact)
    assertClose("maxSU[$node]", stat.maxSU[node], expectedAvrU + 1.5 * expectedSko)
    assertClose("minSU[$node]", stat.minSU[node], expectedAvrU - 1.5 * expectedSko)
    assertClose("maxI[$node]", stat.maxI[node], expectedMaxI)
    assertClose("rmsI[$node]", stat.rmsI[node], expectedRmsI)
    println("  TrackStat: maxU/minU/avrU/skoU/exContactU/maxI/rmsI: OK")

    // Data.write2csv должен выдать строку заголовка и по строке на узел.
    val csv = File.createTempFile("ots-history-", ".csv")
    try {
        quietly { Data(calc.tracks).write2csv(csv.absolutePath, 0) }
        val lines = csv.readLines(Charsets.UTF_8)
        check(lines.size == track.mesh.size + 1) {
            "CSV: строк ${lines.size}, ожидалось ${track.mesh.size + 1}"
        }
        check(lines.first().startsWith("meshNode,maxU,minU")) { "CSV: неверный заголовок" }
    } finally {
        csv.delete()
    }
    println("  Data.write2csv: OK")

    // Проверка перехода поезда через правую границу и возврата на левую.
    val wrapCalc = quietly {
        val c = buildReturnWireCase(withReturnWire = false, mutualScale = 0.0)
        check(c.calcOts())
        c
    }
    val wrapEps = wrapCalc.tracks.map { it.eps }.toTypedArray()
    val wrapImit = MoveImitator(wrapCalc, wrapEps, 100.0)
    quietly { check(wrapImit.tic()) { "tic() с переходом границы не выполнил расчёт" } }
    for (t in wrapEps.indices) {
        wrapEps[t].forEach { train ->
            assertClose("переход через границу T$t", train.point, wrapCalc.tracks[t].mesh.startX)
        }
    }
    println("  переход поезда через границу: OK")

    println()
    println("История, перемещение и статистика проверены. Ошибок нет.")
}
