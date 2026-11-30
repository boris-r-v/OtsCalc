package ots.calc

import ots.complex.*
import ots.makeTrack
import ots.oneTrackCompute
import ots.quiet
import ots.twoTrackCompute
import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertTrue
import org.junit.jupiter.api.DisplayName
import org.junit.jupiter.api.Test

@DisplayName("Инварианты решателя связанных линий")
class SolverInvariantTest {

    private fun assertComplexClose(expected: Complex, actual: Complex, tol: Double, message: String) {
        assertEquals(expected.re, actual.re, tol, "$message, re")
        assertEquals(expected.im, actual.im, tol, "$message, im")
    }

    private fun maxMod(values: Array<Complex>): Double = values.maxOf { it.mod }

    private fun assertScaled(
        expected: Array<Complex>,
        actual: Array<Complex>,
        factor: Double,
        tol: Double,
        message: String
    ) {
        val scale = maxOf(1.0, maxMod(expected) * factor)
        for (i in expected.indices) {
            val diff = (actual[i] - expected[i] * factor).mod
            assertTrue(diff / scale <= tol, "$message, узел $i: $diff")
        }
    }

    @Test
    fun `решение линейно по току источников`() {
        val calc = oneTrackCompute()
        assertTrue(quiet { calc.calcOts() })
        val track = calc.tracks[0]
        val u1 = track.U.copyOf()
        val i1 = track.I.copyOf()

        track.fot[0].value = 200.0.R
        track.eps[0].value = 200.0.R
        assertTrue(quiet { calc.calcOts() })

        assertScaled(u1, track.U, 2.0, 1e-10, "U")
        assertScaled(i1, track.I, 2.0, 1e-10, "I")
    }

    @Test
    fun `решение подчиняется суперпозиции источников`() {
        fun case(eps: Array<PV>, fot: Array<PV>): Compute {
            // У каждой мгновенной схемы должна быть своя сетка: Mesh хранит
            // список путей и не должен накапливать пути разных расчётов.
            val mesh = Mesh(0.0, 2.0, 0.5)
            val track = makeTrack("T", mesh, fot = fot, eps = eps)
            return quiet { Compute(arrayOf(track), emptyArray(), arrayOf(mesh), RelativeResist()) }
        }

        val a = case(arrayOf(PV(0.5, 100.0.R)), arrayOf(PV(0.0, 100.0.R)))
        val b = case(arrayOf(PV(1.5, 100.0.R)), arrayOf(PV(0.0, 100.0.R)))
        val c = case(
            arrayOf(PV(0.5, 100.0.R), PV(1.5, 100.0.R)),
            arrayOf(PV(0.0, 200.0.R))
        )
        assertTrue(quiet { a.calcOts() })
        assertTrue(quiet { b.calcOts() })
        assertTrue(quiet { c.calcOts() })

        val ua = a.tracks[0].U
        val ub = b.tracks[0].U
        val uc = c.tracks[0].U
        for (i in uc.indices) {
            assertComplexClose(ua[i] + ub[i], uc[i], 1e-9, "U, узел $i")
        }
    }

    @Test
    fun `падение напряжения на МПС равно току на сопротивление`() {
        val calc = twoTrackCompute(withMps = true)
        assertTrue(quiet { calc.calcOts() })
        val t1 = calc.tracks[0]
        val t2 = calc.tracks[1]
        val idx = 2 // координата 1.0 км при шаге 0.5 км
        val current = calc.getMpsI()[0]
        val residual = (t1.U[idx] - t2.U[idx]) - current * 0.01.R
        assertTrue(residual.mod < 1e-8, "невязка на МПС: ${residual.mod}")
    }

    @Test
    fun `МПС одного пути между соседними узлами`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        val track = makeTrack(
            "T",
            mesh,
            fot = arrayOf(PV(0.0, 100.0.R)),
            eps = arrayOf(PV(2.0, 100.0.R))
        )
        val mps = Mps(track, track, 1.0, 1.5, 0.01.R)
        val calc = quiet {
            Compute(arrayOf(track), arrayOf(mps), arrayOf(mesh), RelativeResist())
        }
        assertTrue(quiet { calc.calcOts() })

        val residual = (track.U[2] - track.U[3]) - calc.getMpsI()[0] * 0.01.R
        assertTrue(residual.mod < 1e-8, "невязка на МПС одного пути: ${residual.mod}")
    }

    @Test
    fun `МПС между разными сетками`() {
        val mesh1 = Mesh(0.0, 2.0, 0.5)
        val mesh2 = Mesh(10.0, 12.0, 0.5)
        val t1 = makeTrack(
            "T1",
            mesh1,
            fot = arrayOf(PV(0.0, 100.0.R)),
            eps = arrayOf(PV(1.0, 100.0.R))
        )
        val t2 = makeTrack("T2", mesh2)
        val mps = Mps(t1, t2, 1.0, 11.0, 0.01.R)
        val calc = quiet {
            Compute(arrayOf(t1, t2), arrayOf(mps), arrayOf(mesh1, mesh2), RelativeResist())
        }
        assertTrue(quiet { calc.calcOts() })

        val residual = (t1.U[2] - t2.U[2]) - calc.getMpsI()[0] * 0.01.R
        assertTrue(residual.mod < 1e-8, "невязка на межсетевом МПС: ${residual.mod}")
    }

    @Test
    fun `взаимное сопротивление влияет на второй путь`() {
        val without = twoTrackCompute(mutual = null)
        val with = twoTrackCompute(mutual = complex(0.05, 0.3))
        assertTrue(quiet { without.calcOts() })
        assertTrue(quiet { with.calcOts() })

        val passiveWithout = without.tracks[1].U
        val passiveWith = with.tracks[1].U
        assertTrue(passiveWithout.all { it.mod < 1e-12 }, "без связи второй путь должен быть нулевым")
        assertTrue(passiveWith.any { it.mod > 1e-9 }, "взаимное сопротивление не учтено")
        assertTrue(passiveWith.indices.any {
            (passiveWith[it] - passiveWithout[it]).mod > 1e-9
        })
    }

    @Test
    fun `без взаимных сопротивлений пути независимы`() {
        val calc = twoTrackCompute(mutual = null)
        assertTrue(quiet { calc.calcOts() })
        assertTrue(calc.tracks[1].U.all { it.mod < 1e-12 })
        assertTrue(calc.tracks[1].I.all { it.mod < 1e-12 })
    }

    @Test
    fun `токи сегментов согласованы с токами узлов`() {
        val calc = oneTrackCompute()
        assertTrue(quiet { calc.calcOts() })
        val track = calc.tracks[0]
        val seg = calc.segmentCurrents(track)
        val n = track.U.size
        assertEquals(n - 1, seg.size)

        assertComplexClose(
            0.5 * (-track.U[0] / track.Rv0 + seg[0]),
            track.I[0],
            1e-9,
            "первый узел"
        )
        for (i in 1 until n - 1) {
            assertComplexClose(0.5 * (seg[i - 1] + seg[i]), track.I[i], 1e-9, "узел $i")
        }
        assertComplexClose(
            0.5 * (seg[n - 2] + track.U[n - 1] / track.Rvn),
            track.I[n - 1],
            1e-9,
            "последний узел"
        )
    }

    @Test
    fun `однородная линия использует по одной матрице Z и Y`() {
        val calc = oneTrackCompute()
        val info = calc.coupledSolverInfo()
        assertTrue(info.contains("уникальных Z 1"), info)
        assertTrue(info.contains("уникальных Y 1"), info)
    }

    @Test
    fun `неоднородная линия использует несколько матриц`() {
        val calc = oneTrackCompute(
            r = arrayOf(PV(0.0, 0.1.R), PV(1.0, 0.2.R))
        )
        val info = calc.coupledSolverInfo()
        assertTrue(info.contains("уникальных Z 2"), info)
        assertTrue(info.contains("уникальных Y 2"), info)
    }

    @Test
    fun `нулевые источники дают нулевое поле`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        val track = makeTrack(
            "T",
            mesh,
            fot = arrayOf(PV(0.0, 0.0.R)),
            eps = arrayOf(PV(1.0, 0.0.R))
        )
        val calc = quiet { Compute(arrayOf(track), emptyArray(), arrayOf(mesh), RelativeResist()) }
        assertTrue(calc.calcOts())
        assertTrue(track.U.all { it.mod < 1e-12 })
        assertTrue(track.I.all { it.mod < 1e-12 })
    }
}
