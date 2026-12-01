package ru.vniizht.asuterkortes.collab.usurt.rtn.verification

import org.apache.commons.math3.complex.Complex
import org.junit.jupiter.api.Assertions.assertTrue
import org.junit.jupiter.api.Test
import ru.vniizht.asuterkortes.collab.usurt.rtn.ac.OtsAcHeterogRailSolver
import java.io.FileNotFoundException
import java.util.Locale
import kotlin.math.abs
import kotlin.math.max

/**
 * Сравнение прямого решателя с COMSOL Multiphysics 5.6.
 *
 * Допуски проекта: напряжение до 2 %, ток до 3 %.
 */
class ComsolReturnWireTest {

    private data class Scenario(
        val title: String,
        val withReturnWire: Boolean,
        val mutualScale: Double,
        val nodesFile: String,
        val midFile: String
    )

    private class Reference(val x: DoubleArray, val columns: Map<String, DoubleArray>) {
        operator fun get(name: String): DoubleArray =
            columns[name] ?: error("В CSV нет колонки $name")
    }

    private data class ErrorStats(
        val maxAbs: Double,
        val meanAbs: Double,
        val maxPercent: Double,
        val meanPercent: Double
    )

    private fun readReference(name: String): Reference {
        val stream = javaClass.getResourceAsStream("/comsol/$name")
            ?: throw FileNotFoundException("/comsol/$name")
        val lines = stream.bufferedReader(Charsets.UTF_8).readLines().filter { it.isNotBlank() }
        check(lines.size >= 2) { "Пустой файл COMSOL: $name" }
        val header = lines.first().split(',').map { it.trim() }
        val rows = lines.drop(1).map { line -> line.split(',').map { it.trim().toDouble() } }
        val x = DoubleArray(rows.size) { rows[it][0] }
        val columns = header.drop(1).mapIndexed { index, column ->
            column to DoubleArray(rows.size) { rows[it][index + 1] }
        }.toMap()
        return Reference(x, columns)
    }

    private fun stats(reference: DoubleArray, calculated: DoubleArray): ErrorStats {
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

    /** Решение комплексной СЛАУ A*x = b методом Гаусса с выбором ведущего элемента. */
    private fun solve(a0: Array<Array<Complex>>, b0: Array<Complex>): Array<Complex> {
        val n = b0.size
        val a = Array(n) { i -> a0[i].copyOf() }
        val b = b0.copyOf()
        for (col in 0 until n) {
            var pivot = col
            for (row in col + 1 until n) {
                if (a[row][col].abs() > a[pivot][col].abs()) pivot = row
            }
            require(a[pivot][col].abs() > 1e-14) { "Матрица вырождена" }
            if (pivot != col) {
                val t = a[col]; a[col] = a[pivot]; a[pivot] = t
                val tb = b[col]; b[col] = b[pivot]; b[pivot] = tb
            }
            val p = a[col][col]
            for (j in col until n) a[col][j] = a[col][j].divide(p)
            b[col] = b[col].divide(p)
            for (row in 0 until n) {
                if (row == col) continue
                val f = a[row][col]
                if (f.abs() == 0.0) continue
                for (j in col until n) {
                    a[row][j] = a[row][j].subtract(a[col][j].multiply(f))
                }
                b[row] = b[row].subtract(b[col].multiply(f))
            }
        }
        return b
    }

    /**
     * Токи сегментов по напряжениям в узлах. Это независимая проверка:
     * Z и Y строятся здесь по исходным данным сценария, а не берутся
     * из внутренних полей решателя.
     */
    private fun segmentAmps(
        solver: OtsAcHeterogRailSolver,
        withReturnWire: Boolean,
        mutualScale: Double
    ): Array<Array<Complex>> {
        val trackCount = if (withReturnWire) 4 else 2
        val coords = solver.mesh(0).coords
        val dX = coords[1] - coords[0]

        fun mutual(a: Int, b: Int): Complex {
            val im = when {
                (a == 0 && b == 1) || (a == 1 && b == 0) -> 0.3066
                (a == 2 && b == 3) || (a == 3 && b == 2) -> 0.2466
                (a == 0 && b == 2) || (a == 2 && b == 0) ||
                    (a == 1 && b == 3) || (a == 3 && b == 1) -> 0.2918
                else -> 0.2615
            }
            return Complex(0.0493 * mutualScale, im * mutualScale)
        }

        val z = Array(trackCount) { a ->
            Array(trackCount) { b ->
                if (a == b) {
                    val re = if (a < 2) 0.12615 else 0.1276
                    val im = if (a < 2) 0.5871 else 0.7150
                    Complex(re * dX, im * dX)
                } else {
                    mutual(a, b).multiply(dX)
                }
            }
        }

        val u = Array(trackCount) { t -> solver.track(t).railVolts() }
        val n = coords.size
        return Array(n - 1) { s ->
            val dU = Array(trackCount) { t -> u[t][s].subtract(u[t][s + 1]) }
            solve(z, dU)
        }
    }

    @Test
    fun `двухпутный участок с ОП и без ОП совпадает с COMSOL`() {
        val scenarios = listOf(
            Scenario(
                "с ОП, исходные данные COMSOL",
                withReturnWire = true,
                mutualScale = 1.0,
                nodesFile = "with_op_nodes.csv",
                midFile = "with_op_mid.csv"
            ),
            Scenario(
                "без ОП, исходные данные COMSOL",
                withReturnWire = false,
                mutualScale = 1.0,
                nodesFile = "without_op_nodes.csv",
                midFile = "without_op_mid.csv"
            ),
            Scenario(
                "с ОП, ослабленная взаимная связь k_vzm = 0.5",
                withReturnWire = true,
                mutualScale = 0.5,
                nodesFile = "with_op_kvzm_0_5_nodes.csv",
                midFile = "with_op_kvzm_0_5_mid.csv"
            )
        )

        for (scenario in scenarios) {
            println("=== ${scenario.title} ===")
            val solver = ReturnWireCase.build(scenario.withReturnWire, scenario.mutualScale)
            assertTrue(solver.calcOts(), "Расчёт не выполнен: ${scenario.title}")

            val nodes = readReference(scenario.nodesFile)
            val mid = readReference(scenario.midFile)
            val amps = segmentAmps(solver, scenario.withReturnWire, scenario.mutualScale)
            for (t in 0 until solver.totalTrackQty()) {
                val volts = solver.track(t).railVolts()
                val calcU = DoubleArray(volts.size) { volts[it].abs() }
                val calcI = DoubleArray(amps.size) { amps[it][t].abs() }
                val u = stats(nodes["u$t"], calcU)
                val i = stats(mid["i$t"], calcI)
                println(
                    String.format(
                        Locale.US,
                        "  путь %d: U max %.4f%%, mean %.4f%% | I max %.4f%%, mean %.4f%%",
                        t, u.maxPercent, u.meanPercent, i.maxPercent, i.meanPercent
                    )
                )
                assertTrue(
                    u.maxPercent <= 2.0,
                    "${scenario.title}, путь $t: U ${u.maxPercent}% > 2%"
                )
                assertTrue(
                    i.maxPercent <= 3.0,
                    "${scenario.title}, путь $t: I ${i.maxPercent}% > 3%"
                )
            }
        }
    }
}
