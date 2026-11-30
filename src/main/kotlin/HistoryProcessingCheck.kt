import ots.calc.Compute
import ots.calc.Mesh
import ots.calc.Mps
import ots.calc.PV
import ots.calc.RelativeResist
import ots.calc.Track
import ots.complex.Complex
import ots.complex.R
import ots.complex.I
import ots.statistic.AcFotSplitter
import ots.statistic.Data
import ots.statistic.MoveImitator
import ots.statistic.TrackStat
import java.io.File
import java.io.OutputStream
import java.io.PrintStream
import java.io.PrintWriter
import kotlin.math.abs
import kotlin.math.max
import kotlin.math.pow
import kotlin.math.roundToInt
import kotlin.math.sqrt

/**
 * Проверка имитации движения ЭПС на переменном токе.
 *
 * На каждом шаге ток поезда делится между двумя соседними ФОТ обратно
 * пропорционально расстоянию до них. Поезд проезжает всю расчётную зону,
 * включая участки за крайними ФОТ; история мгновенных схем сохраняется
 * в Track.histU/histI.
 *
 * Для визуальной проверки каждого кадра в каталог build/ac_movement
 * выгружаются snapshots.csv (U и I вдоль пути) и sources.csv
 * (положение и ток ЭПС, токи ФОТ). Анимацию строит вспомогательный
 * скрипт tools/python/animate_ots.py.
 *
 * Запуск:
 *   gradlew runMain -PmainClass=HistoryProcessingCheckKt --offline
 *   gradlew runMain -PmainClass=HistoryProcessingCheckKt --offline --args="build/ac_movement"
 */
private const val MESH_START = 0.0
private const val MESH_END = 40.0
private const val MESH_DX = 0.2
private val FOT_X = doubleArrayOf(2.0, 20.0, 38.0)
private const val EPS_X0 = 0.0
private const val EPS_XN = 40.0
private const val EPS_I = 1000.0
private const val D_EPS = 0.4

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

/**
 * Собирает участок переменного тока: один путь, три ФОТ и заданное
 * количество поездов. Начальные токи ФОТ выставляются так, чтобы их сумма
 * совпадала с суммой токов ЭПС (требование проверки исходных данных).
 */
private fun buildAcMovementCase(
    trainPositions: DoubleArray = doubleArrayOf(EPS_X0),
    trainCurrents: DoubleArray = doubleArrayOf(EPS_I)
): Compute {
    require(trainPositions.size == trainCurrents.size)

    val mesh = Mesh(MESH_START, MESH_END, MESH_DX)
    val zeroU = arrayOf(PV(0.0, 0.0.R))
    val r = arrayOf(PV(MESH_START, 0.12615.R + 0.5871.I))
    val rp = arrayOf(PV(MESH_START, 20.0.R))

    val totalTrainI = trainCurrents.sum()
    val fot = arrayOf(
        PV(FOT_X[0], totalTrainI.R),
        PV(FOT_X[1], 0.0.R),
        PV(FOT_X[2], 0.0.R)
    )
    val eps = trainPositions.indices.map { i ->
        PV(trainPositions[i], trainCurrents[i].R)
    }.toTypedArray()

    val track = Track("RR", mesh, r, rp, fot, eps, null, null, zeroU)
    return Compute(
        arrayOf(track),
        emptyArray<Mps>(),
        arrayOf(mesh),
        RelativeResist()
    )
}

/** Ожидаемые доли тока поезда для ФОТ с координатами [fotX]. */
private fun expectedFotShares(x: Double, fotX: DoubleArray): DoubleArray {
    val shares = DoubleArray(fotX.size)
    if (fotX.size == 1) {
        shares[0] = 1.0
        return shares
    }
    if (x <= fotX.first()) {
        shares[0] = 1.0
        return shares
    }
    if (x >= fotX.last()) {
        shares[fotX.lastIndex] = 1.0
        return shares
    }
    var i = 0
    while (i < fotX.size - 2 && x >= fotX[i + 1]) i++
    val span = fotX[i + 1] - fotX[i]
    val shareRight = (x - fotX[i]) / span
    shares[i] = 1.0 - shareRight
    shares[i + 1] = shareRight
    return shares
}

/** Сверяет токи ФОТ с аналитическим распределением по расстоянию. */
private fun assertFotSplit(track: Track, tol: Double = 1e-9) {
    val train = track.eps.single()
    val shares = expectedFotShares(train.point, FOT_X)
    var sum = 0.R
    for (i in FOT_X.indices) {
        val expected = train.value * shares[i]
        val actual = track.fot[i].value
        assertClose(
            "ФОТ ${FOT_X[i]} км при x=${train.point}",
            (actual - expected).mod,
            0.0,
            tol
        )
        sum += actual
    }
    assertClose(
        "сумма токов ФОТ при x=${train.point}",
        (sum - train.value).mod,
        0.0,
        tol
    )
}

/** Выгружает один кадр для анимации. */
private class SnapshotWriter(dir: File) : AutoCloseable {
    private val snapshots: PrintWriter
    private val sources: PrintWriter

    init {
        dir.mkdirs()
        snapshots = File(dir, "snapshots.csv").printWriter()
        sources = File(dir, "sources.csv").printWriter()
        snapshots.println("frame,track,trainX,x,U,Ure,Uim,I,Ire,Iim")
        sources.println("frame,track,kind,x,I,Ire,Iim")
    }

    fun append(frame: Int, track: Track) {
        val trainX = track.eps.firstOrNull()?.point ?: Double.NaN
        track.mesh.X.forEachIndexed { i, x ->
            val u = track.U[i]
            val cur = track.I[i]
            snapshots.println(
                "$frame,${track.name},$trainX,$x," +
                    "${u.mod},${u.re},${u.im},${cur.mod},${cur.re},${cur.im}"
            )
        }
        track.eps.forEach { e ->
            sources.println(
                "$frame,${track.name},eps,${e.point},${e.value.mod},${e.value.re},${e.value.im}"
            )
        }
        track.fot.forEach { f ->
            sources.println(
                "$frame,${track.name},fot,${f.point},${f.value.mod},${f.value.re},${f.value.im}"
            )
        }
    }

    override fun close() {
        snapshots.close()
        sources.close()
    }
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

fun main(args: Array<String>) {
    println("Проверка движения ЭПС на переменном токе с делением тока между ФОТ")
    val outDir = File(args.getOrNull(0) ?: "build/ac_movement")
    val steps = ((EPS_XN - EPS_X0) / D_EPS).roundToInt()
    check(abs(EPS_X0 + steps * D_EPS - EPS_XN) < 1e-9) {
        "Шаг dEps=$D_EPS не укладывается в зону ${EPS_X0}..${EPS_XN}"
    }

    val calc = quietly { buildAcMovementCase() }
    val track = calc.tracks[0]
    val splitter = AcFotSplitter(calc)
    val imit = MoveImitator(calc, arrayOf(track.eps), D_EPS, wrap = false)

    // Рабочая схема обработки — потоковая, без хранения всех схем.
    // ArrayProcessor накапливает среднее, СКО, min/max/positive mean и
    // максимальный RMS по скользящему окну.
    val uProcessor = ArrayProcessor(
        track.U.size,
        ArrayProcessor.ProcessingConfig(
            calculateMean = true,
            calculateStdDev = true,
            calculateMax = true,
            calculateMin = true,
            calculatePositiveMean = false,
            rmsConfigs = listOf(ArrayProcessor.RmsConfig(5))
        )
    )
    val iProcessor = ArrayProcessor(
        track.I.size,
        ArrayProcessor.ProcessingConfig(
            calculateMean = true,
            calculateMax = true,
            rmsConfigs = listOf(ArrayProcessor.RmsConfig(5))
        )
    )
    val uRealProcessor = ArrayProcessor(
        track.U.size,
        ArrayProcessor.ProcessingConfig(
            calculateMean = false,
            calculatePositiveMean = true
        )
    )
    fun feedProcessors() {
        uProcessor.processArray(DoubleArray(track.U.size) { track.U[it].mod })
        iProcessor.processArray(DoubleArray(track.I.size) { track.I[it].mod })
        uRealProcessor.processArray(DoubleArray(track.U.size) { track.U[it].re })
    }

    // Начальная схема: поезд на левой границе, весь ток уходит в первый ФОТ.
    splitter.update()
    assertFotSplit(track)
    quietly { check(calc.calcOts()) { "Начальный расчёт не сошёлся" } }
    feedProcessors()

    // В рабочем режиме история не хранится: U/I сразу уходят в ArrayProcessor.
    // Здесь histU/histI оставлены только как независимый оракул для проверки
    // потоковых результатов; рабочий путь — calcOts(recordHistory = false).
    val writer = SnapshotWriter(outDir)
    try {
        writer.append(0, track)
        for (step in 1..steps) {
            imit.move()
            splitter.update()
            assertFotSplit(track)
            quietly {
                check(calc.calcOts()) { "Расчёт мгновенной схемы $step не сошёлся" }
            }
            check(track.histU[0].size == step + 1) {
                "histU: ${track.histU[0].size}, ожидалось ${step + 1}"
            }
            check(track.histI[0].size == step + 1) {
                "histI: ${track.histI[0].size}, ожидалось ${step + 1}"
            }
            check(track.histOk.size == step + 1 && track.histOk.all { it }) {
                "histOk: размер ${track.histOk.size}, ожидалось ${step + 1} успешных шагов"
            }
            feedProcessors()
            writer.append(step, track)
        }
    } finally {
        writer.close()
    }

    val expectedFrames = steps + 1
    check(track.histU[0].size == expectedFrames)
    check(track.histI[0].size == expectedFrames)
    check(track.histOk.size == expectedFrames && track.histOk.all { it })
    for (node in track.U.indices) {
        assertClose(
            "histU[$node].last",
            (track.histU[node].last() - track.U[node]).mod,
            0.0
        )
        assertClose(
            "histI[$node].last",
            (track.histI[node].last() - track.I[node]).mod,
            0.0
        )
    }
    assertClose("конечное положение ЭПС", track.eps[0].point, EPS_XN)
    println("  история ($expectedFrames схем) и проезд зоны ${EPS_X0}..${EPS_XN} км: OK")

    // Проверка суммирования токов нескольких ЭПС на одной сетке.
    val multi = quietly {
        buildAcMovementCase(doubleArrayOf(8.0, 30.0), doubleArrayOf(400.0, 600.0))
    }
    AcFotSplitter(multi).update()
    val multiTrack = multi.tracks[0]
    val expectedFot = doubleArrayOf(
        400.0 * (20.0 - 8.0) / 18.0,
        400.0 * (8.0 - 2.0) / 18.0 + 600.0 * (38.0 - 30.0) / 18.0,
        600.0 * (30.0 - 20.0) / 18.0
    )
    for (i in expectedFot.indices) {
        assertClose("суммарный ток ФОТ[$i]", multiTrack.fot[i].value.re, expectedFot[i])
    }
    println("  суммирование токов двух ЭПС по ФОТ: OK")

    // Проверка статистики по истории в выбранном узле (x = 20 км).
    val node = ((20.0 - MESH_START) / MESH_DX).roundToInt()
    val stat = TrackStat(track, 5)
    val uHist = track.histU[node]
    val iHist = track.histI[node]

    val expectedMaxU = uHist.maxOf { it.mod }
    val expectedMinU = uHist.minOf { it.mod }
    val expectedAvrU = uHist.sumOf { it.mod } / uHist.size
    // Положительное напряжение — это среднее по положительным действительным
    // частям (как ArrayProcessor.calculatePositiveMean), а не по модулям.
    val positiveU = uHist.map { it.re }.filter { it > 0 }
    val expectedPosAvrU = if (positiveU.isEmpty()) 0.0 else positiveU.average()
    val expectedSko = sqrt(uHist.sumOf { (expectedAvrU - it.mod).pow(2.0) } / uHist.size)
    val expectedExContact = 100.0 * uHist.count { it.mod > 150.0 } / uHist.size
    val expectedMaxI = iHist.maxOf { it.mod }
    val expectedRmsI = rmsOracle(iHist, 5)
    val expectedAvrI = iHist.sumOf { it.mod } / iHist.size

    // Потоковая обработка ArrayProcessor должна давать те же результаты,
    // что и независимый расчёт по сохранённой истории.
    val uArray = uProcessor.getResult()
    val iArray = iProcessor.getResult()
    val uRealArray = uRealProcessor.getResult()
    check(uProcessor.getProcessedCount() == expectedFrames) {
        "ArrayProcessor обработал ${uProcessor.getProcessedCount()} схем, ожидалось $expectedFrames"
    }
    assertClose("ArrayProcessor mean U", uArray.mean!![node], expectedAvrU)
    assertClose("ArrayProcessor stdDev U", uArray.stdDev!![node], expectedSko)
    assertClose("ArrayProcessor max U", uArray.max!![node], expectedMaxU)
    assertClose("ArrayProcessor min U", uArray.min!![node], expectedMinU)
    assertClose("ArrayProcessor positiveMean U", uRealArray.positiveMean!![node], expectedPosAvrU)
    assertClose("ArrayProcessor RMS U", uArray.rmsResults["rms_5"]!![node], rmsOracle(uHist, 5))
    assertClose("ArrayProcessor mean I", iArray.mean!![node], expectedAvrI)
    assertClose("ArrayProcessor max I", iArray.max!![node], expectedMaxI)
    assertClose("ArrayProcessor RMS I", iArray.rmsResults["rms_5"]!![node], expectedRmsI)
    println("  ArrayProcessor: mean/stdDev/min/max/positiveMean/RMS: OK")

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
    println("  TrackStat: maxU/minU/avrU/posAvrU/skoU/exContactU/maxI/rmsI: OK")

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

    // Проверка переноса через границу и ограничения положения.
    val wrapCalc = quietly { buildAcMovementCase() }
    val wrapTrack = wrapCalc.tracks[0]
    wrapTrack.eps[0].point = MESH_END - 0.1
    MoveImitator(wrapCalc, arrayOf(wrapTrack.eps), 0.2, wrap = true).move()
    assertClose("перенос через правую границу", wrapTrack.eps[0].point, MESH_START)

    val clampCalc = quietly { buildAcMovementCase() }
    val clampTrack = clampCalc.tracks[0]
    clampTrack.eps[0].point = MESH_END - 0.1
    MoveImitator(clampCalc, arrayOf(clampTrack.eps), 0.2, wrap = false).move()
    assertClose("ограничение на правой границе", clampTrack.eps[0].point, MESH_END)
    println("  движение без переноса и с переносом через границу: OK")

    println()
    println("Кадры для анимации: ${File(outDir, "snapshots.csv").absolutePath}")
    println("Источники:          ${File(outDir, "sources.csv").absolutePath}")
    println("Анимация:           python tools/python/animate_ots.py")
    println()
    println("История, проезд зоны, деление тока по ФОТ и статистика проверены. Ошибок нет.")
}
