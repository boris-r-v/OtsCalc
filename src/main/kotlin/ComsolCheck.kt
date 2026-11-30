import ots.calc.*
import ots.calc.Mesh
import ots.calc.Track
import java.io.File
import java.io.OutputStream
import java.io.PrintStream
import java.util.Locale
import kotlin.math.abs
import kotlin.math.max

/**
 * Сравнение прямого решателя связанных линий с COMSOL Multiphysics 5.6
 * для участка 25 кВ, 2 пути, с ОП и без ОП.
 *
 * Данные COMSOL выгружены из модели
 * `Отраб ОТС ПеремТок 2путн с ОП.mph` программой `tools/comsol/RunOneAc.java`
 * и лежат в `docs/comsol/`.
 *
 * Запуск:
 *   gradlew runMain -PmainClass=ComsolCheckKt --offline
 */
private const val U_LIMIT_PERCENT = 2.0
private const val I_LIMIT_PERCENT = 3.0

private data class Scenario(
    val title: String,
    val withReturnWire: Boolean,
    val mutualScale: Double,
    val nodesFile: String,
    val midFile: String
)

internal class Reference(val x: DoubleArray, val columns: Map<String, DoubleArray>) {
    operator fun get(name: String): DoubleArray =
        columns[name] ?: error("В CSV нет колонки $name")
}

internal fun readReference(path: String): Reference {
    val file = File(path)
    check(file.exists()) { "Нет файла с результатами COMSOL: ${file.absolutePath}" }
    val lines = file.readLines(Charsets.UTF_8).filter { it.isNotBlank() }
    check(lines.size >= 2) { "Пустой файл COMSOL: ${file.absolutePath}" }
    val header = lines.first().split(',').map { it.trim() }
    val rows = lines.drop(1).map { line -> line.split(',').map { it.trim().toDouble() } }
    val x = DoubleArray(rows.size) { rows[it][0] }
    val columns = header.drop(1).mapIndexed { index, name ->
        name to DoubleArray(rows.size) { rows[it][index + 1] }
    }.toMap()
    return Reference(x, columns)
}

internal data class ErrorStats(
    val maxAbs: Double,
    val meanAbs: Double,
    val maxPercent: Double,
    val meanPercent: Double
)

internal fun stats(reference: DoubleArray, calculated: DoubleArray): ErrorStats {
    require(reference.size == calculated.size) {
        "Размеры не совпадают: COMSOL ${reference.size}, Kotlin ${calculated.size}"
    }
    var maxAbs = 0.0
    var sumAbs = 0.0
    var refMax = 0.0
    var count = 0
    for (i in reference.indices) {
        if (!reference[i].isFinite() || !calculated[i].isFinite()) continue
        val d = abs(reference[i] - calculated[i])
        maxAbs = max(maxAbs, d)
        sumAbs += d
        refMax = max(refMax, abs(reference[i]))
        count++
    }
    check(count > 0) { "Нет конечных точек для сравнения" }
    val meanAbs = sumAbs / count
    val scale = if (refMax > 0.0) refMax else 1.0
    return ErrorStats(maxAbs, meanAbs, maxAbs / scale * 100.0, meanAbs / scale * 100.0)
}

private fun buildQuiet(scenario: Scenario): Compute {
    val realOut = System.out
    val sink = PrintStream(OutputStream.nullOutputStream())
    System.setOut(sink)
    try {
        val calc = buildReturnWireCase(
            useCoupledSolver = true,
            withReturnWire = scenario.withReturnWire,
            mutualScale = scenario.mutualScale
        )
        check(calc.calcOts()) { "Расчёт не сошёлся: ${scenario.title}" }
        return calc
    } finally {
        System.setOut(realOut)
        sink.close()
    }
}

private fun checkScenario(scenario: Scenario): Boolean {
    println()
    println("=== ${scenario.title} ===")
    val calc = buildQuiet(scenario)
    val nodes = readReference(scenario.nodesFile)
    val mid = readReference(scenario.midFile)
    val tracks = calc.tracks
    val trackCount = if (scenario.withReturnWire) 4 else 2
    val names = listOf("RR1", "RR2", "OP1", "OP2")
    var passed = true

    println("  узлов COMSOL: ${nodes.x.size}, середин сегментов: ${mid.x.size}")
    for (t in 0 until trackCount) {
        val u = stats(
            nodes["u$t"],
            DoubleArray(tracks[t].U.size) { tracks[t].U[it].mod }
        )
        val i = stats(
            mid["i$t"],
            calc.segmentCurrents(tracks[t]).map { it.mod }.toDoubleArray()
        )
        val uOk = u.maxPercent <= U_LIMIT_PERCENT
        val iOk = i.maxPercent <= I_LIMIT_PERCENT
        if (!uOk || !iOk) passed = false
        println(
            String.format(
                Locale.US,
                "  %-4s U: max %.4f%%, mean %.4f%% %s | I: max %.4f%%, mean %.4f%% %s",
                names[t],
                u.maxPercent, u.meanPercent, if (uOk) "OK" else "FAIL",
                i.maxPercent, i.meanPercent, if (iOk) "OK" else "FAIL"
            )
        )
    }

    val mpsI = calc.getMpsI().map { it.mod }
    println("  Токи МПС (справочно), А: " + mpsI.joinToString(", ") {
        String.format(Locale.US, "%.3f", it)
    })
    println("  Итог: ${if (passed) "OK" else "FAIL"}")
    return passed
}

fun main() {
    val base = File("docs/comsol")
    val scenarios = listOf(
        Scenario(
            "с ОП, исходные данные COMSOL",
            withReturnWire = true,
            mutualScale = 1.0,
            nodesFile = File(base, "with_op_nodes.csv").path,
            midFile = File(base, "with_op_mid.csv").path
        ),
        Scenario(
            "без ОП, исходные данные COMSOL",
            withReturnWire = false,
            mutualScale = 1.0,
            nodesFile = File(base, "without_op_nodes.csv").path,
            midFile = File(base, "without_op_mid.csv").path
        ),
        Scenario(
            "с ОП, ослабленная взаимная связь k_vzm = 0.5",
            withReturnWire = true,
            mutualScale = 0.5,
            nodesFile = File(base, "with_op_kvzm_0_5_nodes.csv").path,
            midFile = File(base, "with_op_kvzm_0_5_mid.csv").path
        )
    )

    println("Сравнение прямого решателя с COMSOL Multiphysics 5.6")
    println("Участок 25 кВ, 2 пути, 8...52 км, шаг 0.1 км")
    println("Допуски: U <= ${U_LIMIT_PERCENT}%, I <= ${I_LIMIT_PERCENT}% (по сегментам)")

    var allPassed = true
    for (scenario in scenarios) {
        allPassed = checkScenario(scenario) && allPassed
    }
    println()
    println(if (allPassed) "Все сценарии в допусках." else "Есть сценарии вне допусков.")
    if (!allPassed) kotlin.system.exitProcess(1)
}
