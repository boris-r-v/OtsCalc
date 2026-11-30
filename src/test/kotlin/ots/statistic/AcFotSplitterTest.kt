package ots.statistic

import ots.calc.Compute
import ots.calc.Mesh
import ots.calc.PV
import ots.calc.RelativeResist
import ots.calc.Track
import ots.calc.Real
import ots.complex.R
import ots.makeTrack
import ots.quiet
import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertTrue
import org.junit.jupiter.api.DisplayName
import org.junit.jupiter.api.Test

@DisplayName("Распределение тока ЭПС между соседними ФОТ")
class AcFotSplitterTest {

    private fun track(
        name: String,
        mesh: Mesh,
        fot: List<Double>,
        eps: List<Double>,
        current: Real = 100.0.R
    ): Track = makeTrack(
        name,
        mesh,
        fot = fot.map { PV(it, 0.0.R) }.toTypedArray(),
        eps = eps.map { PV(it, current) }.toTypedArray()
    )

    private fun compute(tracks: List<Track>, meshes: List<Mesh>): Compute =
        quiet { Compute(tracks.toTypedArray(), emptyArray(), meshes.toTypedArray(), RelativeResist()) }

    private fun compute(vararg tracks: Track): Compute =
        compute(tracks.toList(), tracks.map { it.mesh }.distinct())

    private fun assertFot(expected: List<Double>, track: Track) {
        assertEquals(expected.size, track.fot.size, "число ФОТ")
        expected.forEachIndexed { i, value ->
            assertEquals(value, track.fot[i].value.re, 1e-9, "ФОТ $i")
            assertEquals(0.0, track.fot[i].value.im, 1e-9, "ФОТ $i, im")
        }
    }

    @Test
    fun `ток делится обратно пропорционально расстоянию`() {
        val mesh = Mesh(0.0, 10.0, 1.0)
        val t = track("T", mesh, listOf(0.0, 10.0), listOf(2.5))
        AcFotSplitter(compute(t)).update()
        assertFot(listOf(75.0, 25.0), t)
    }

    @Test
    fun `в середине пролёта ток делится пополам`() {
        val mesh = Mesh(0.0, 10.0, 1.0)
        val t = track("T", mesh, listOf(0.0, 10.0), listOf(5.0))
        AcFotSplitter(compute(t)).update()
        assertFot(listOf(50.0, 50.0), t)
    }

    @Test
    fun `поезд точно на ФОТ отдаёт весь ток этому ФОТ`() {
        val mesh = Mesh(0.0, 10.0, 1.0)
        val left = track("T", mesh, listOf(0.0, 10.0), listOf(0.0))
        AcFotSplitter(compute(left)).update()
        assertFot(listOf(100.0, 0.0), left)
    }

    @Test
    fun `поезд на правом ФОТ отдаёт весь ток ему`() {
        val mesh = Mesh(0.0, 10.0, 1.0)
        val t = track("T", mesh, listOf(0.0, 10.0), listOf(10.0))
        AcFotSplitter(compute(t)).update()
        assertFot(listOf(0.0, 100.0), t)
    }

    @Test
    fun `ток суммируется по нескольким поездам`() {
        val mesh = Mesh(0.0, 10.0, 1.0)
        val t = track("T", mesh, listOf(0.0, 10.0), listOf(2.0, 6.0))
        AcFotSplitter(compute(t)).update()
        // 2 км: 80/20; 6 км: 40/60
        assertFot(listOf(120.0, 80.0), t)
    }

    @Test
    fun `несколько путей одной сетки делят общий набор ФОТ`() {
        val mesh = Mesh(0.0, 10.0, 1.0)
        val t1 = track("T1", mesh, listOf(0.0), listOf(5.0))
        val t2 = track("T2", mesh, listOf(10.0), listOf(7.5))
        AcFotSplitter(compute(t1, t2)).update()
        // t1: 50/50; t2: 25/75
        assertFot(listOf(75.0), t1)
        assertFot(listOf(125.0), t2)
    }

    @Test
    fun `разные сетки распределяются независимо`() {
        val mesh1 = Mesh(0.0, 10.0, 1.0)
        val mesh2 = Mesh(0.0, 10.0, 1.0)
        val t1 = track("T1", mesh1, listOf(0.0, 10.0), listOf(2.5))
        val t2 = track("T2", mesh2, listOf(0.0, 10.0), listOf(7.5))
        AcFotSplitter(compute(listOf(t1, t2), listOf(mesh1, mesh2))).update()
        assertFot(listOf(75.0, 25.0), t1)
        assertFot(listOf(25.0, 75.0), t2)
    }

    @Test
    fun `повторный вызов не накапливает ток`() {
        val mesh = Mesh(0.0, 10.0, 1.0)
        val t = track("T", mesh, listOf(0.0, 10.0), listOf(2.5))
        val splitter = AcFotSplitter(compute(t))
        splitter.update()
        splitter.update()
        assertFot(listOf(75.0, 25.0), t)
    }

    @Test
    fun `при отсутствии ФОТ распределение ничего не делает`() {
        val mesh = Mesh(0.0, 10.0, 1.0)
        val t = track("T", mesh, emptyList(), listOf(5.0))
        AcFotSplitter(compute(t)).update()
        assertTrue(t.fot.isEmpty())
        assertEquals(100.0, t.eps[0].value.re, 0.0)
    }

    @Test
    fun `совпадающие координаты ФОТ не приводят к делению на ноль`() {
        val mesh = Mesh(0.0, 10.0, 1.0)
        val t = track("T", mesh, listOf(5.0, 5.0), listOf(5.0))
        AcFotSplitter(compute(t)).update()
        assertFot(listOf(100.0, 0.0), t)
    }

    @Test
    fun `отрицательный ток делится пропорционально`() {
        val mesh = Mesh(0.0, 10.0, 1.0)
        val t = track("T", mesh, listOf(0.0, 10.0), listOf(2.5), current = (-100.0).R)
        AcFotSplitter(compute(t)).update()
        assertFot(listOf(-75.0, -25.0), t)
    }

    @Test
    fun `поезд на среднем ФОТ из трёх`() {
        val mesh = Mesh(0.0, 10.0, 1.0)
        val t = track("T", mesh, listOf(0.0, 5.0, 10.0), listOf(5.0))
        AcFotSplitter(compute(t)).update()
        assertFot(listOf(0.0, 100.0, 0.0), t)
    }

    @Test
    fun `поезд левее первого ФОТ относится к первому`() {
        val mesh = Mesh(0.0, 10.0, 1.0)
        val t = track("T", mesh, listOf(2.0, 8.0), listOf(1.0))
        AcFotSplitter(compute(t)).update()
        assertFot(listOf(100.0, 0.0), t)
    }

    @Test
    fun `поезд правее последнего ФОТ относится к последнему`() {
        val mesh = Mesh(0.0, 10.0, 1.0)
        val t = track("T", mesh, listOf(2.0, 8.0), listOf(9.0))
        AcFotSplitter(compute(t)).update()
        assertFot(listOf(0.0, 100.0), t)
    }


}
