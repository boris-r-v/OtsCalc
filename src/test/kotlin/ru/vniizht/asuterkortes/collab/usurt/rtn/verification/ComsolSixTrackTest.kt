package ru.vniizht.asuterkortes.collab.usurt.rtn.verification

import org.apache.commons.math3.complex.Complex
import org.junit.jupiter.api.Assertions.assertTrue
import org.junit.jupiter.api.Test
import ru.vniizht.asuterkortes.collab.usurt.rtn.ac.OtsAcHeterogRailSolver
import java.util.Locale

/**
 * Сравнение 6-путевого варианта с COMSOL Multiphysics 5.6.
 *
 * Допуски проекта: напряжение до 2 %, ток до 3 %.
 */
class ComsolSixTrackTest {

    /**
     * Токи сегментов по напряжениям в узлах. Независимая проверка:
     * матрица Z строится здесь по исходным данным, а не берётся
     * из внутренних полей решателя.
     */
    private fun segmentAmps(solver: OtsAcHeterogRailSolver): Array<Array<Complex>> {
        val meshTracks = listOf(intArrayOf(0, 1, 2), intArrayOf(3), intArrayOf(4, 5))
        val result = Array(solver.totalTrackQty()) { t ->
            Array(solver.track(t).railVolts().size - 1) { Complex.ZERO }
        }

        for (m in 0..2) {
            val idx = meshTracks[m]
            val coords = solver.mesh(m).coords
            val dX = coords[1] - coords[0]
            val k = idx.size
            val z = Array(k) { a ->
                Array(k) { b ->
                    if (a == b) {
                        Complex(0.12615 * dX, 0.5871 * dX)
                    } else {
                        Complex(0.04 * dX, 0.3 * dX)
                    }
                }
            }
            val u = Array(k) { a -> solver.track(idx[a]).railVolts() }
            val n = coords.size
            for (s in 0 until n - 1) {
                val dU = Array(k) { a -> u[a][s].subtract(u[a][s + 1]) }
                val i = ComsolSupport.solve(z, dU)
                for (a in 0 until k) result[idx[a]][s] = i[a]
            }
        }
        return result
    }

    @Test
    fun `шестипутевой вариант совпадает с COMSOL`() {
        val solver = SixTrackCase.build()
        assertTrue(solver.calcOts(), "Расчёт 6-путевого варианта не выполнен")

        val seg = segmentAmps(solver)
        for (t in 0 until solver.totalTrackQty()) {
            val nodes = ComsolSupport.readReference("six_tr${t}_nodes.csv")
            val mid = ComsolSupport.readReference("six_tr${t}_mid.csv")
            val volts = solver.track(t).railVolts()
            val calcU = DoubleArray(volts.size) { volts[it].abs() }
            val calcI = DoubleArray(seg[t].size) { seg[t][it].abs() }
            val u = ComsolSupport.stats(nodes["u$t"], calcU)
            val i = ComsolSupport.stats(mid["i$t"], calcI)
            println(
                String.format(
                    Locale.US,
                    "  T%d U: max %.4f%%, mean %.4f%% | I: max %.4f%%, mean %.4f%%",
                    t, u.maxPercent, u.meanPercent, i.maxPercent, i.meanPercent
                )
            )
            assertTrue(u.maxPercent <= 2.0, "T$t: U ${u.maxPercent}% > 2%")
            assertTrue(i.maxPercent <= 3.0, "T$t: I ${i.maxPercent}% > 3%")
        }
    }
}
