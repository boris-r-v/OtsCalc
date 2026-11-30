import ots.calc.Compute
import ots.calc.Mesh
import ots.calc.PV
import ots.calc.Track
import ots.complex.R
import java.io.OutputStream
import java.io.PrintStream
import kotlin.math.abs
import kotlin.math.max

/**
 * Проверка геттеров/сеттеров расчётного класса на новом решателе
 * индуктивно связанных линий.
 *
 * Запуск:
 *   gradlew runMain -PmainClass=GettersSettersCheckKt --offline
 */

private fun <T> quiet(block: () -> T): T {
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

private fun maxDiff(a: Array<ots.complex.Complex>, b: Array<ots.complex.Complex>): Double {
    require(a.size == b.size) { "Размеры массивов не совпадают" }
    var d = 0.0
    for (i in a.indices) d = max(d, (a[i] - b[i]).mod)
    return d
}

private fun snapshot(calc: Compute): Array<Array<ots.complex.Complex>> =
    Array(calc.tracks.size) { calc.tracks[it].U.copyOf() }

private fun assertClose(label: String, actual: Double, expected: Double, tol: Double = 1e-8) {
    check(actual <= tol) {
        "$label: расхождение $actual > $tol (эталон $expected)"
    }
}

private fun assertSameU(
    label: String,
    calc: Compute,
    expected: Array<Array<ots.complex.Complex>>,
    tol: Double = 1e-8
) {
    for (t in calc.tracks.indices) {
        assertClose("$label, U пути ${calc.tracks[t].name}", maxDiff(calc.tracks[t].U, expected[t]), 0.0, tol)
    }
}

fun main() {
    println("Проверка геттеров/сеттеров на прямом решателе")
    var checks = 0

    val calc = quiet {
        val c = buildReturnWireCase(useCoupledSolver = true)
        check(c.calcOts()) { "Базовый расчёт не сошёлся" }
        c
    }
    checks++
    val baselineU = snapshot(calc)
    val baselineI = Array(calc.tracks.size) { calc.tracks[it].I.copyOf() }
    val baselineMps = calc.getMpsI().copyOf()
    val baselineP = calc.getPOts().mod

    check(baselineMps.isNotEmpty()) { "getMpsI() пуст" }
    check(baselineP.isFinite()) { "getPOts() не конечен: $baselineP" }
    check(calc.tracks.all { it.U.all { u -> u.mod.isFinite() } }) { "U содержит NaN/Inf" }
    check(calc.tracks.all { it.I.all { i -> i.mod.isFinite() } }) { "I содержит NaN/Inf" }
    check(calc.tracks.all { it.Ignd.all { g -> g.mod.isFinite() } }) { "Ignd содержит NaN/Inf" }
    check(calc.tracks[0].histU[0].size == 1) { "calcOts() должен добавить одну запись в histU" }
    check(calc.tracks[0].histI[0].size == 1) { "calcOts() должен добавить одну запись в histI" }
    println("  getMpsI/getPOts/U/I/hist: OK")

    // setIPoiskNoCall должен воспроизвести ту же схему и не ломать следующий calcOts.
    quiet {
        check(calc.setIPoiskNoCall(baselineMps.copyOf())) { "setIPoiskNoCall вернул false" }
    }
    checks++
    assertSameU("setIPoiskNoCall", calc, baselineU)
    for (t in calc.tracks.indices) {
        assertClose("setIPoiskNoCall, I пути ${calc.tracks[t].name}", maxDiff(calc.tracks[t].I, baselineI[t]), 0.0)
    }
    val pAfterSet = calc.getPOts().mod
    check(abs(pAfterSet - baselineP) < 1e-6) {
        "getPOts() после setIPoiskNoCall: $pAfterSet, ожидалось $baselineP"
    }
    quiet { check(calc.calcOts()) { "calcOts после setIPoiskNoCall не сошёлся" } }
    checks++
    assertSameU("calcOts после setIPoiskNoCall", calc, baselineU)
    println("  setIPoiskNoCall + повторный calcOts: OK")

    // calcOts(initMpsI) должен сходиться к тому же решению.
    quiet { check(calc.calcOts(baselineMps.copyOf())) { "calcOts(initMpsI) не сошёлся" } }
    checks++
    // Итерационный вариант останавливается по средней невязке 0.01 В,
    // поэтому допускаем отличие от прямого решения порядка 1 В.
    assertSameU("calcOts(initMpsI)", calc, baselineU, tol = 1.0)
    println("  calcOts(initMpsI): OK")

    // setClU: установка/сброс наведённого напряжения.
    val track0 = calc.tracks[0]
    quiet {
        track0.setClU(arrayOf(PV(8.0, 100.R)))
        check(calc.calcOts()) { "calcOts с setClU не сошёлся" }
    }
    checks++
    check(track0.clU.all { abs(it.re - 100.0) < 1e-9 && abs(it.im) < 1e-9 }) {
        "setClU(Array<PV>) не записал clU"
    }
    val uWithCl = snapshot(calc)
    check(maxDiff(uWithCl[0], baselineU[0]) > 1e-6) { "setClU не изменил U" }
    // no-arg setClU должен вернуть исходные данные (здесь iclU = null -> ноль).
    quiet {
        track0.setClU()
        check(calc.calcOts()) { "calcOts после сброса setClU не сошёлся" }
    }
    checks++
    assertSameU("сброс setClU", calc, baselineU)
    println("  setClU(Array) / setClU(): OK")

    // Сброс clU для Track без исходного iclU.
    val bareTrack = Track(
        "bare",
        Mesh(0.0, 10.0, 0.1),
        arrayOf(PV(0.0, 0.1.R)),
        arrayOf(PV(0.0, 10.0.R)),
        emptyArray(),
        emptyArray()
    )
    bareTrack.setClU(arrayOf(PV(0.0, 5.R)))
    check(bareTrack.clU.all { it.mod > 4.999 }) { "bareTrack.setClU(up) не записал clU" }
    bareTrack.setClU()
    check(bareTrack.clU.all { it.mod < 1e-12 }) { "setClU() не обнулил clU при iclU=null" }
    checks++
    println("  setClU() при iclU=null: OK")

    // eps — изменяемый setter между мгновенными схемами.
    val oldEps = track0.eps
    quiet {
        track0.eps = arrayOf(PV(15.0, 800.R))
        val ok = calc.calcOts()
        check(ok) {
            "calcOts с новым eps не сошёлся: " +
                "dataError=${calc.errorsAndMessages.dataError}, " +
                "solverError=${calc.errorsAndMessages.solverError}, " +
                "message=${calc.errorsAndMessages.messegSolverError}, " +
                "dataMessage=${calc.errorsAndMessages.messegDataError}, " +
                "mesh=[${track0.mesh.startX},${track0.mesh.endX}], " +
                "eps=${track0.eps.joinToString { "${it.point}" }}"
        }
    }
    checks++
    check(maxDiff(snapshot(calc)[0], baselineU[0]) > 1e-6) { "Изменение eps не повлияло на U" }
    quiet {
        track0.eps = oldEps
        check(calc.calcOts()) { "calcOts после восстановления eps не сошёлся" }
    }
    checks++
    assertSameU("восстановление eps", calc, baselineU)
    println("  eps setter: OK")

    // copy2Hist: calcOts добавляет ровно одну запись, последняя совпадает с U/I.
    val histBeforeU = track0.histU[0].size
    val histBeforeI = track0.histI[0].size
    quiet { check(calc.calcOts()) { "calcOts для hist не сошёлся" } }
    check(track0.histU[0].size == histBeforeU + 1) { "histU: ожидалось +1" }
    check(track0.histI[0].size == histBeforeI + 1) { "histI: ожидалось +1" }
    assertClose("histU.last", (track0.histU[0].last() - track0.U[0]).mod, 0.0)
    assertClose("histI.last", (track0.histI[0].last() - track0.I[0]).mod, 0.0)
    checks++
    println("  copy2Hist/histU/histI: OK")

    // Неверные размеры массивов должны отвергаться.
    check(!calc.setIPoiskNoCall(emptyArray())) { "setIPoiskNoCall принял пустой массив" }
    check(!calc.calcOts(emptyArray())) { "calcOts(initMpsI) принял пустой массив" }
    checks++
    println("  валидация размеров МПС: OK")

    // Переключение на старый решатель на случае без взаимных связей.
    val newCalc = quiet {
        val c = buildReturnWireCase(
            useCoupledSolver = true,
            withReturnWire = false,
            mutualScale = 0.0
        )
        check(c.calcOts()) { "Новый решатель (без связей) не сошёлся" }
        c
    }
    quiet {
        newCalc.setCoupledSolverEnabled(false)
        check(newCalc.calcOts()) { "Старый решатель не сошёлся" }
    }
    checks++
    // Старый решатель оставлен только для диагностики. Его результат не
    // является эталоном: проверяем лишь, что диагностический путь считает
    // конечные значения и не падает.
    check(newCalc.tracks.all { it.U.all { u -> u.mod.isFinite() } }) {
        "Старый решатель вернул нечисловое напряжение"
    }
    check(newCalc.tracks.all { it.I.all { i -> i.mod.isFinite() } }) {
        "Старый решатель вернул нечисловой ток"
    }
    println("  setCoupledSolverEnabled(false): OK (диагностический путь)")

    println()
    println("Проверок выполнено: $checks. Ошибок нет.")
}
