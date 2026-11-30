package ots.calc

import ots.complex.Complex
import ots.complex.R
import ots.makeTrack
import ots.oneTrackCompute
import ots.quiet
import ots.twoTrackCompute
import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertFalse
import org.junit.jupiter.api.Assertions.assertThrows
import org.junit.jupiter.api.Assertions.assertTrue
import org.junit.jupiter.api.DisplayName
import org.junit.jupiter.api.Test
import kotlin.math.abs

@DisplayName("Валидация исходных данных и состояние расчёта")
class ComputeValidationTest {

    private fun maxDiff(a: Array<Complex>, b: Array<Complex>): Double {
        var d = 0.0
        for (i in a.indices) d = maxOf(d, (a[i] - b[i]).mod)
        return d
    }

    @Test
    fun `корректная схема рассчитывается`() {
        val calc = oneTrackCompute()
        assertTrue(calc.calcOts())
        assertFalse(calc.errorsAndMessages.dataError)
        assertFalse(calc.errorsAndMessages.solverError)
        assertTrue(calc.tracks[0].U.all { it.mod.isFinite() })
        assertTrue(calc.tracks[0].I.all { it.mod.isFinite() })
        assertEquals(1, calc.tracks[0].histU[0].size)
        assertEquals(1, calc.tracks[0].histI[0].size)
        assertEquals(listOf(true), calc.tracks[0].histOk)
    }

    @Test
    fun `по умолчанию используется прямой решатель связанных линий`() {
        val calc = oneTrackCompute()
        assertTrue(calc.computingSettings.useCoupledSolver)
        assertTrue(calc.coupledSolverInfo().isNotEmpty())
    }

    @Test
    fun `отсутствие ФОТ и ЭПС является ошибкой данных`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        val track = makeTrack("T", mesh)
        val calc = quiet { Compute(arrayOf(track), emptyArray(), arrayOf(mesh), RelativeResist()) }
        assertTrue(calc.errorsAndMessages.dataError)
        assertTrue(calc.errorsAndMessages.messegDataError.contains("Массивы ФОТ и/или ЭПС не заданы"))
        assertFalse(calc.calcOts())
    }

    @Test
    fun `ФОТ вне сетки является ошибкой данных`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        val track = makeTrack(
            "T",
            mesh,
            fot = arrayOf(PV(3.0, 100.0.R)),
            eps = arrayOf(PV(1.0, 100.0.R))
        )
        val calc = quiet { Compute(arrayOf(track), emptyArray(), arrayOf(mesh), RelativeResist()) }
        assertTrue(calc.errorsAndMessages.dataError)
        assertTrue(calc.errorsAndMessages.messegDataError.contains("ФОТ"))
        assertFalse(calc.calcOts())
    }

    @Test
    fun `ЭПС вне сетки является ошибкой данных`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        val track = makeTrack(
            "T",
            mesh,
            fot = arrayOf(PV(0.0, 100.0.R)),
            eps = arrayOf(PV(3.0, 100.0.R))
        )
        val calc = quiet { Compute(arrayOf(track), emptyArray(), arrayOf(mesh), RelativeResist()) }
        assertTrue(calc.errorsAndMessages.dataError)
        assertTrue(calc.errorsAndMessages.messegDataError.contains("поездов"))
        assertFalse(calc.calcOts())
        assertTrue(calc.errorsAndMessages.solverError)
        assertTrue(calc.errorsAndMessages.messegSolverError.contains("Ошибка исходных данных"))
    }

    @Test
    fun `ЗАЗ вне сетки отвергается при создании пути`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        assertThrows(TrackOutOfMeshException::class.java) {
            makeTrack("T", mesh, zaz = arrayOf(PV(3.0, 1.0.R)))
        }
    }

    @Test
    fun `сосредоточенное сопротивление вне сетки отвергается при создании пути`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        assertThrows(TrackOutOfMeshException::class.java) {
            makeTrack("T", mesh, Rtch = arrayOf(PV(3.0, 1.0.R)))
        }
    }

    @Test
    fun `МПС вне сетки отвергается при создании`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        val t1 = makeTrack("T1", mesh)
        val t2 = makeTrack("T2", mesh)
        assertThrows(TrackOutOfMeshException::class.java) {
            Mps(t1, t2, 3.0, 1.0, 0.01.R)
        }
        assertThrows(TrackOutOfMeshException::class.java) {
            Mps(t1, t2, 1.0, 3.0, 0.01.R)
        }
    }

    @Test
    fun `расхождение суммы токов ФОТ и ЭПС выдаёт предупреждение`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        val track = makeTrack(
            "T",
            mesh,
            fot = arrayOf(PV(0.0, 100.0.R)),
            eps = arrayOf(PV(1.0, 200.0.R))
        )
        val calc = quiet { Compute(arrayOf(track), emptyArray(), arrayOf(mesh), RelativeResist()) }
        assertFalse(calc.errorsAndMessages.dataError)
        assertTrue(calc.errorsAndMessages.messegDataError.contains("расходится более чем на 5"))
    }

    @Test
    fun `неверный размер массива токов МПС отвергается`() {
        val calc = twoTrackCompute(withMps = true)
        assertFalse(calc.calcOts(emptyArray()))
        assertTrue(calc.errorsAndMessages.messegSolverError.contains("Количество элементов"))
        assertFalse(calc.setIPoiskNoCall(emptyArray()))
        assertTrue(calc.errorsAndMessages.messegSolverError.contains("Количество элементов"))
    }

    @Test
    fun `токи сегментов доступны только прямому решателю`() {
        val calc = oneTrackCompute()
        assertTrue(calc.calcOts())
        calc.setCoupledSolverEnabled(false)
        assertThrows(IllegalArgumentException::class.java) {
            calc.segmentCurrents(calc.tracks[0])
        }
    }

    @Test
    fun `мощность до расчёта равна минус единице`() {
        val calc = oneTrackCompute()
        val p = calc.getPOts()
        assertEquals(-1.0, p.re, 0.0)
        assertEquals(0.0, p.im, 0.0)
    }

    @Test
    fun `мощность после расчёта конечна`() {
        val calc = oneTrackCompute()
        assertTrue(calc.calcOts())
        val p = calc.getPOts()
        assertTrue(p.re.isFinite())
        assertTrue(p.im.isFinite())
    }

    @Test
    fun `повторный расчёт не меняет решение`() {
        val calc = oneTrackCompute()
        assertTrue(calc.calcOts())
        val u = calc.tracks[0].U.copyOf()
        val i = calc.tracks[0].I.copyOf()
        assertTrue(calc.calcOts())
        assertEquals(0.0, maxDiff(u, calc.tracks[0].U), 0.0)
        assertEquals(0.0, maxDiff(i, calc.tracks[0].I), 0.0)
        assertEquals(2, calc.tracks[0].histU[0].size)
    }

    @Test
    fun `setIPoiskNoCall не портит следующий расчёт`() {
        val calc = twoTrackCompute(withMps = true)
        assertTrue(calc.calcOts())
        val baselineU = Array(calc.tracks.size) { calc.tracks[it].U.copyOf() }
        val baselineI = Array(calc.tracks.size) { calc.tracks[it].I.copyOf() }
        val mps = calc.getMpsI().copyOf()
        assertTrue(calc.setIPoiskNoCall(mps))
        assertTrue(calc.calcOts())
        for (t in calc.tracks.indices) {
            assertEquals(0.0, maxDiff(baselineU[t], calc.tracks[t].U), 1e-9, "U пути $t")
            assertEquals(0.0, maxDiff(baselineI[t], calc.tracks[t].I), 1e-9, "I пути $t")
        }
    }

    @Test
    fun `история растёт на каждом успешном расчёте`() {
        val calc = oneTrackCompute()
        repeat(3) { assertTrue(calc.calcOts()) }
        assertEquals(3, calc.tracks[0].histU[0].size)
        assertEquals(3, calc.tracks[0].histI[0].size)
    }

    @Test
    fun `расчёт без истории не накапливает историю`() {
        val calc = oneTrackCompute()
        assertTrue(calc.calcOts(recordHistory = false))
        val track = calc.tracks[0]
        assertEquals(0, track.histU[0].size)
        assertEquals(0, track.histI[0].size)
        assertTrue(track.histOk.isEmpty())
        assertTrue(track.U.all { it.mod.isFinite() })
    }

    @Test
    fun `неудачный расчёт сохраняет шаг истории и помечает его`() {
        val calc = oneTrackCompute()
        assertTrue(calc.calcOts())
        val track = calc.tracks[0]
        val previous = track.U.copyOf()

        track.eps[0].point = 3.0 // вне сетки 0...2
        assertFalse(calc.calcOts())

        assertEquals(listOf(true, false), track.histOk)
        assertEquals(2, track.histU[0].size)
        assertEquals(2, track.histI[0].size)
        for (i in previous.indices) {
            assertEquals(previous[i].re, track.histU[i].last().re, 1e-12, "U, узел $i")
            assertEquals(previous[i].im, track.histU[i].last().im, 1e-12, "U, узел $i")
        }
    }

    @Test
    fun `сетка не должна содержать путь вне массива tracks`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        val t1 = makeTrack("T1", mesh)
        makeTrack("T2", mesh) // остаётся в mesh.tracks, но не передаётся в Compute
        assertThrows(IllegalArgumentException::class.java) {
            Compute(arrayOf(t1), emptyArray(), arrayOf(mesh), RelativeResist())
        }
    }

    @Test
    fun `путь должен ссылаться на сетку из массива meshes`() {
        val mesh1 = Mesh(0.0, 2.0, 0.5)
        val mesh2 = Mesh(0.0, 2.0, 0.5)
        val t1 = makeTrack("T1", mesh1)
        assertThrows(IllegalArgumentException::class.java) {
            Compute(arrayOf(t1), emptyArray(), arrayOf(mesh2), RelativeResist())
        }
    }

    @Test
    fun `повторяющиеся сетки отвергаются`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        val t1 = makeTrack("T1", mesh)
        assertThrows(IllegalArgumentException::class.java) {
            Compute(arrayOf(t1), emptyArray(), arrayOf(mesh, mesh), RelativeResist())
        }
    }

    @Test
    fun `МПС может соединять один путь в разных узлах`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        val t1 = makeTrack("T1", mesh)
        val mps = Mps(t1, t1, 0.5, 1.0, 0.01.R)
        assertEquals(1, mps.startMeshIdx)
        assertEquals(2, mps.endMeshIdx)
    }

    @Test
    fun `МПС не может соединять один и тот же узел`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        val t1 = makeTrack("T1", mesh)
        assertThrows(IllegalArgumentException::class.java) {
            Mps(t1, t1, 1.0, 1.0, 0.01.R)
        }
        // Обе точки попадают в один узел после округления.
        assertThrows(IllegalArgumentException::class.java) {
            Mps(t1, t1, 1.0, 1.1, 0.01.R)
        }
    }

    @Test
    fun `МПС с нечисловыми параметрами отвергается`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        val t1 = makeTrack("T1", mesh)
        val t2 = makeTrack("T2", mesh)
        assertThrows(IllegalArgumentException::class.java) {
            Mps(t1, t2, Double.NaN, 1.0, 0.01.R)
        }
        assertThrows(IllegalArgumentException::class.java) {
            Mps(t1, t2, 1.0, 1.0, Double.NaN.R)
        }
    }

    @Test
    fun `сумма токов ФОТ и ЭПС сохраняется в простой схеме`() {
        val calc = oneTrackCompute()
        assertTrue(calc.calcOts())
        val track = calc.tracks[0]
        val sumFot = track.fot.sumOf { it.value.mod }
        val sumEps = track.eps.sumOf { it.value.mod }
        assertEquals(100.0, sumFot, 1e-9)
        assertEquals(100.0, sumEps, 1e-9)
        assertTrue(abs(sumFot - sumEps) < 1e-9)
    }
}
