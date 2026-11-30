package ots.calc

import ots.complex.R
import ots.makeTrack
import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertSame
import org.junit.jupiter.api.Assertions.assertTrue
import org.junit.jupiter.api.DisplayName
import org.junit.jupiter.api.Test

@DisplayName("Путь: параметры, наведённое напряжение, история")
class TrackTest {

    @Test
    fun `волновое сопротивление рассчитывается по параметрам линии`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        val track = makeTrack(
            "T",
            mesh,
            r = arrayOf(PV(0.0, 0.1.R)),
            rp = arrayOf(PV(0.0, 10.0.R))
        )
        assertEquals(1.0, track.Rv0.re, 1e-12)
        assertEquals(1.0, track.Rvn.re, 1e-12)
    }

    @Test
    fun `явно заданное волновое сопротивление используется`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        val track = makeTrack("T", mesh, iRv0 = 5.0.R, iRvn = 7.0.R)
        assertEquals(5.0, track.Rv0.re, 0.0)
        assertEquals(7.0, track.Rvn.re, 0.0)
    }

    @Test
    fun `setClU с массивом распределяет напряжение по сетке`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        val track = makeTrack("T", mesh)
        track.setClU(arrayOf(PV(0.0, 5.0.R), PV(1.0, 10.0.R)))
        assertEquals(5.0, track.clU[0].re, 0.0)
        for (i in 1 until mesh.size) {
            assertEquals(10.0, track.clU[i].re, 0.0, "узел $i")
        }
    }

    @Test
    fun `setClU без аргумента восстанавливает исходные данные`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        val track = makeTrack(
            "T",
            mesh,
            iclU = arrayOf(PV(0.0, 1.0.R), PV(1.0, 2.0.R))
        )
        track.setClU(arrayOf(PV(0.0, 99.0.R)))
        track.setClU()
        assertEquals(1.0, track.clU[0].re, 0.0)
        for (i in 1 until mesh.size) {
            assertEquals(2.0, track.clU[i].re, 0.0, "узел $i")
        }
    }

    @Test
    fun `setClU без аргумента обнуляет напряжение при отсутствии исходных данных`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        val track = makeTrack("T", mesh)
        track.setClU(arrayOf(PV(0.0, 5.0.R)))
        track.setClU()
        track.clU.forEachIndexed { i, value ->
            assertEquals(0.0, value.mod, 0.0, "узел $i")
        }
    }

    @Test
    fun `copy2Hist сохраняет снимок, а не ссылку на массив`() {
        val mesh = Mesh(0.0, 1.0, 0.5)
        val track = makeTrack("T", mesh)
        track.U = Array(mesh.size) { (it + 1).R }
        track.I = Array(mesh.size) { (it + 10).R }
        track.copy2Hist()

        track.U[0] = 99.0.R
        track.I[0] = -99.0.R

        assertEquals(1.0, track.histU[0].single().re, 0.0)
        assertEquals(10.0, track.histI[0].single().re, 0.0)
        assertEquals(2.0, track.histU[1].single().re, 0.0)
    }

    @Test
    fun `неудачный шаг истории сохраняет предыдущие значения`() {
        val mesh = Mesh(0.0, 1.0, 0.5)
        val track = makeTrack("T", mesh)
        track.U = Array(mesh.size) { (it + 1).R }
        track.I = Array(mesh.size) { (it + 10).R }
        track.copy2Hist(true)

        track.U = Array(mesh.size) { 99.0.R }
        track.I = Array(mesh.size) { (-99.0).R }
        track.copy2Hist(false)

        assertEquals(listOf(true, false), track.histOk)
        assertEquals(1.0, track.histU[0].last().re, 0.0)
        assertEquals(10.0, track.histI[0].last().re, 0.0)

        track.U = Array(mesh.size) { 5.0.R }
        track.I = Array(mesh.size) { 6.0.R }
        track.copy2Hist(true)
        assertEquals(listOf(true, false, true), track.histOk)
        assertEquals(5.0, track.histU[0].last().re, 0.0)
    }

    @Test
    fun `путь регистрируется в своей сетке`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        val track = makeTrack("T", mesh)
        assertSame(track, mesh.tracks.single())
        assertTrue(mesh.tracks.contains(track))
    }
}
