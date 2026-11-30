package ots.statistic

import ots.calc.Compute
import ots.calc.Mesh
import ots.calc.PV
import ots.calc.RelativeResist
import ots.calc.Track
import ots.complex.R
import ots.makeTrack
import ots.quiet
import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertFalse
import org.junit.jupiter.api.Assertions.assertThrows
import org.junit.jupiter.api.Assertions.assertTrue
import org.junit.jupiter.api.DisplayName
import org.junit.jupiter.api.Test

@DisplayName("Имитация движения поездов")
class MoveImitatorTest {

    private fun case(
        mesh: Mesh = Mesh(0.0, 2.0, 0.5),
        epsPoints: List<Double> = listOf(1.0)
    ): Pair<Compute, Track> {
        val track = makeTrack(
            "T",
            mesh,
            fot = arrayOf(PV(0.0, 100.0.R)),
            eps = epsPoints.map { PV(it, 100.0.R) }.toTypedArray()
        )
        val calc = quiet { Compute(arrayOf(track), emptyArray(), arrayOf(mesh), RelativeResist()) }
        return calc to track
    }

    @Test
    fun `move только сдвигает поезд и не считает схему`() {
        val (calc, track) = case()
        val imitator = MoveImitator(calc, arrayOf(track.eps), 0.1, wrap = false)
        imitator.move()
        assertEquals(1.1, track.eps[0].point, 1e-12)
        assertEquals(0, track.histU[0].size)
        assertEquals(0, track.histI[0].size)
    }

    @Test
    fun `при переносе выход за правую границу возвращает в начало`() {
        val (calc, track) = case()
        track.eps[0].point = 1.9
        MoveImitator(calc, arrayOf(track.eps), 0.2, wrap = true).move()
        assertEquals(0.0, track.eps[0].point, 0.0)
    }

    @Test
    fun `при переносе выход за левую границу возвращает в конец`() {
        val (calc, track) = case()
        track.eps[0].point = 0.1
        MoveImitator(calc, arrayOf(track.eps), -0.2, wrap = true).move()
        assertEquals(2.0, track.eps[0].point, 0.0)
    }

    @Test
    fun `точное попадание на правую границу не переносится`() {
        val (calc, track) = case()
        track.eps[0].point = 1.8
        MoveImitator(calc, arrayOf(track.eps), 0.2, wrap = true).move()
        assertEquals(2.0, track.eps[0].point, 0.0)
    }

    @Test
    fun `без переноса поезд останавливается на правой границе`() {
        val (calc, track) = case()
        track.eps[0].point = 1.9
        val imitator = MoveImitator(calc, arrayOf(track.eps), 0.2, wrap = false)
        imitator.move()
        imitator.move()
        assertEquals(2.0, track.eps[0].point, 0.0)
    }

    @Test
    fun `без переноса поезд останавливается на левой границе`() {
        val (calc, track) = case()
        track.eps[0].point = 0.1
        val imitator = MoveImitator(calc, arrayOf(track.eps), -0.2, wrap = false)
        imitator.move()
        imitator.move()
        assertEquals(0.0, track.eps[0].point, 0.0)
    }

    @Test
    fun `отрицательный шаг двигает поезд назад`() {
        val (calc, track) = case()
        MoveImitator(calc, arrayOf(track.eps), -0.3, wrap = false).move()
        assertEquals(0.7, track.eps[0].point, 1e-12)
    }

    @Test
    fun `несколько поездов двигаются вместе`() {
        val (calc, track) = case(epsPoints = listOf(0.5, 1.5))
        MoveImitator(calc, arrayOf(track.eps), 0.2, wrap = false).move()
        assertEquals(0.7, track.eps[0].point, 1e-12)
        assertEquals(1.7, track.eps[1].point, 1e-12)
    }

    @Test
    fun `конструктор проверяет число массивов поездов`() {
        val (calc, _) = case()
        assertThrows(IllegalArgumentException::class.java) {
            MoveImitator(calc, emptyArray(), 0.1)
        }
    }

    @Test
    fun `tic считает схему, затем сдвигает поезд`() {
        val (calc, track) = case()
        val imitator = MoveImitator(calc, arrayOf(track.eps), 0.1, wrap = false)
        assertTrue(imitator.tic())
        assertEquals(1, track.histU[0].size)
        assertEquals(1.1, track.eps[0].point, 1e-12)
    }

    @Test
    fun `tic не двигает поезд при неудачном расчёте`() {
        val (calc, track) = case()
        track.eps[0].point = 3.0 // вне сетки 0...2
        val imitator = MoveImitator(calc, arrayOf(track.eps), 0.1, wrap = false)
        assertFalse(imitator.tic())
        assertEquals(3.0, track.eps[0].point, 0.0)
        assertTrue(calc.errorsAndMessages.dataError)
    }

    @Test
    fun `каждый путь использует границы своей сетки`() {
        val mesh1 = Mesh(0.0, 2.0, 0.5)
        val mesh2 = Mesh(10.0, 12.0, 0.5)
        val t1 = makeTrack(
            "T1",
            mesh1,
            fot = arrayOf(PV(0.0, 100.0.R)),
            eps = arrayOf(PV(1.9, 100.0.R))
        )
        val t2 = makeTrack(
            "T2",
            mesh2,
            fot = arrayOf(PV(10.0, 100.0.R)),
            eps = arrayOf(PV(11.9, 100.0.R))
        )
        val calc = quiet {
            Compute(arrayOf(t1, t2), emptyArray(), arrayOf(mesh1, mesh2), RelativeResist())
        }
        MoveImitator(calc, arrayOf(t1.eps, t2.eps), 0.2, wrap = true).move()
        assertEquals(0.0, t1.eps[0].point, 0.0)
        assertEquals(10.0, t2.eps[0].point, 0.0)
    }
}
