package ru.vniizht.asuterkortes.collab.usurt.rtn.verification

import org.apache.commons.math3.complex.Complex
import org.junit.jupiter.api.Assertions.assertTrue
import org.junit.jupiter.api.Test
import ru.vniizht.asuterkortes.collab.usurt.rtn.ac.OtsAcHeterogRailSolver
import java.util.Locale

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
            ComsolSupport.solve(z, dU)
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

            val nodes = ComsolSupport.readReference(scenario.nodesFile)
            val mid = ComsolSupport.readReference(scenario.midFile)
            val amps = segmentAmps(solver, scenario.withReturnWire, scenario.mutualScale)
            for (t in 0 until solver.totalTrackQty()) {
                val volts = solver.track(t).railVolts()
                val calcU = DoubleArray(volts.size) { volts[it].abs() }
                val calcI = DoubleArray(amps.size) { amps[it][t].abs() }
                val u = ComsolSupport.stats(nodes["u$t"], calcU)
                val i = ComsolSupport.stats(mid["i$t"], calcI)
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
