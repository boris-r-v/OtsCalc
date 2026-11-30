import ots.calc.Compute
import java.io.File
import java.io.OutputStream
import java.io.PrintStream
import java.util.Locale

/**
 * Сравнение 6-путевого варианта с COMSOL 5.6 по модели
 * `Отраб ОТС ПеремТок числен 6путн сетки _4.mph`.
 *
 * Эталонные CSV: docs/comsol/six_tr0_nodes.csv ... six_tr5_mid.csv.
 *
 * Запуск:
 *   gradlew runMain -PmainClass=SixTrackComsolCheckKt --offline
 */
private const val U_LIMIT_PERCENT = 2.0
private const val I_LIMIT_PERCENT = 3.0

private fun buildQuiet(): Compute {
    val realOut = System.out
    val sink = PrintStream(OutputStream.nullOutputStream())
    System.setOut(sink)
    try {
        val calc = buildSixTrackCase(useCoupledSolver = true)
        check(calc.calcOts()) { "Расчёт 6-путевого варианта не сошёлся" }
        return calc
    } finally {
        System.setOut(realOut)
        sink.close()
    }
}

fun main() {
    println("Сравнение 6-путевого варианта с COMSOL Multiphysics 5.6")
    println("25 кВ, 6 путей, сетки 138...180, 152.5...159.5, 170.5...184.5 км")
    println("Допуски: U <= $U_LIMIT_PERCENT%, I <= $I_LIMIT_PERCENT% (по сегментам)")

    val calc = buildQuiet()
    var allPassed = true
    for (t in 0 until 6) {
        val nodes = readReference(File("docs/comsol", "six_tr${t}_nodes.csv").path)
        val mid = readReference(File("docs/comsol", "six_tr${t}_mid.csv").path)
        val uRef = nodes["u$t"]
        val uCalc = DoubleArray(calc.tracks[t].U.size) { calc.tracks[t].U[it].mod }
        val u = stats(uRef, uCalc)
        val i = stats(
            mid["i$t"],
            calc.segmentCurrents(calc.tracks[t]).map { it.mod }.toDoubleArray()
        )
        val uOk = u.maxPercent <= U_LIMIT_PERCENT
        val iOk = i.maxPercent <= I_LIMIT_PERCENT
        if (!uOk || !iOk) allPassed = false
        println(
            String.format(
                Locale.US,
                "  T%d U: max %.4f%%, mean %.4f%% %s | I: max %.4f%%, mean %.4f%% %s",
                t,
                u.maxPercent, u.meanPercent, if (uOk) "OK" else "FAIL",
                i.maxPercent, i.meanPercent, if (iOk) "OK" else "FAIL"
            )
        )
    }

    val mpsI = calc.getMpsI().map { it.mod }
    println("  Токи МПС (справочно), А: " + mpsI.joinToString(", ") {
        String.format(Locale.US, "%.3f", it)
    })
    println()
    println(if (allPassed) "6-путевой вариант в допусках." else "Есть линии вне допусков.")
    if (!allPassed) kotlin.system.exitProcess(1)
}
