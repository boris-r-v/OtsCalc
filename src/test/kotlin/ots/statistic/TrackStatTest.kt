package ots.statistic

import ots.calc.Mesh
import ots.calc.Track
import ots.complex.Complex
import ots.complex.R
import ots.complex.complex
import ots.makeTrack
import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertThrows
import org.junit.jupiter.api.Assertions.assertTrue
import org.junit.jupiter.api.DisplayName
import org.junit.jupiter.api.Test
import org.junit.jupiter.api.io.TempDir
import java.io.File
import java.nio.file.Path
import kotlin.math.pow
import kotlin.math.sqrt

@DisplayName("Статистика по истории мгновенных схем")
class TrackStatTest {

    private val mesh: Mesh = Mesh(0.0, 1.0, 0.5) // 3 узла

    private fun trackWithHistory(
        u: List<List<Complex>>,
        i: List<List<Complex>>
    ): Track {
        val track = makeTrack("T", mesh)
        u.forEachIndexed { node, series -> track.histU[node].addAll(series) }
        i.forEachIndexed { node, series -> track.histI[node].addAll(series) }
        return track
    }

    private fun sameForAllNodes(series: List<Complex>): List<List<Complex>> =
        List(mesh.size) { series }

    private fun sko(values: List<Double>): Double {
        val avg = values.average()
        return sqrt(values.sumOf { (it - avg).pow(2.0) } / values.size)
    }

    @Test
    fun `максимум, минимум, среднее и СКО`() {
        val values = listOf(10.0, 20.0, 30.0)
        val track = trackWithHistory(
            sameForAllNodes(values.map { it.R }),
            sameForAllNodes(values.map { it.R })
        )
        val stat = TrackStat(track, rmsWindow = 2)
        val expectedSko = sko(values)
        for (node in 0 until mesh.size) {
            assertEquals(30.0, stat.maxU[node], 1e-12, "maxU, узел $node")
            assertEquals(10.0, stat.minU[node], 1e-12, "minU, узел $node")
            assertEquals(20.0, stat.avrU[node], 1e-12, "avrU, узел $node")
            assertEquals(expectedSko, stat.skoU[node], 1e-12, "skoU, узел $node")
            assertEquals(20.0 + 1.5 * expectedSko, stat.maxSU[node], 1e-12, "maxSU, узел $node")
            assertEquals(20.0 - 1.5 * expectedSko, stat.minSU[node], 1e-12, "minSU, узел $node")
        }
    }

    @Test
    fun `положительное среднее считается по действительной части`() {
        val series = listOf(complex(-10.0, 0.0), complex(20.0, 0.0), complex(-5.0, 0.0))
        val track = trackWithHistory(sameForAllNodes(series), sameForAllNodes(series))
        val stat = TrackStat(track, rmsWindow = 2)
        assertEquals(35.0 / 3.0, stat.avrU[0], 1e-12)
        assertEquals(20.0, stat.posAvrU[0], 1e-12)
    }

    @Test
    fun `доля превышения допустимого напряжения`() {
        val series = listOf(100.0.R, 200.0.R, 300.0.R)
        val track = trackWithHistory(sameForAllNodes(series), sameForAllNodes(series))
        val stat = TrackStat(track, rmsWindow = 2)
        assertEquals(100.0 * 2.0 / 3.0, stat.exContactU[0], 1e-12)
        assertEquals(0.0, TrackStat(
            trackWithHistory(sameForAllNodes(listOf(10.0.R, 20.0.R, 30.0.R)), sameForAllNodes(listOf(10.0.R, 20.0.R, 30.0.R))),
            rmsWindow = 2
        ).exContactU[0], 0.0)
    }

    @Test
    fun `действующее значение тока по скользящему окну`() {
        val current = listOf(3.0.R, 4.0.R, 5.0.R)
        val track = trackWithHistory(sameForAllNodes(current), sameForAllNodes(current))
        val stat = TrackStat(track, rmsWindow = 2)
        assertEquals(5.0, stat.maxI[0], 1e-12)
        assertEquals(sqrt(41.0 / 2.0), stat.rmsI[0], 1e-12)
    }

    @Test
    fun `постоянный ток даёт тот же RMS`() {
        val current = List(4) { 5.0.R }
        val track = trackWithHistory(sameForAllNodes(current), sameForAllNodes(current))
        val stat = TrackStat(track, rmsWindow = 2)
        assertEquals(5.0, stat.rmsI[0], 1e-12)
        assertEquals(5.0, stat.maxI[0], 1e-12)
    }

    @Test
    fun `окно RMS не может быть не меньше числа схем`() {
        val series = List(3) { 1.0.R }
        val track = trackWithHistory(sameForAllNodes(series), sameForAllNodes(series))
        assertThrows(Exception::class.java) { TrackStat(track, rmsWindow = 3) }
    }

    @Test
    fun `статистика по узлам независима`() {
        val track = trackWithHistory(
            u = listOf(
                List(3) { 10.0.R },
                List(3) { 20.0.R },
                List(3) { 30.0.R }
            ),
            i = listOf(
                List(3) { 1.0.R },
                List(3) { 2.0.R },
                List(3) { 3.0.R }
            )
        )
        val stat = TrackStat(track, rmsWindow = 2)
        assertEquals(listOf(10.0, 20.0, 30.0), stat.maxU.toList())
        assertEquals(listOf(1.0, 2.0, 3.0), stat.maxI.toList())
    }

    @Test
    fun `неудачные шаги не участвуют в статистике`() {
        val u = listOf(10.0.R, 1000.0.R, 20.0.R, 30.0.R)
        val i = listOf(1.0.R, 100.0.R, 2.0.R, 3.0.R)
        val track = trackWithHistory(sameForAllNodes(u), sameForAllNodes(i))
        track.histOk.addAll(listOf(true, false, true, true))

        val stat = TrackStat(track, rmsWindow = 2)
        assertEquals(30.0, stat.maxU[0], 1e-12)
        assertEquals(10.0, stat.minU[0], 1e-12)
        assertEquals(20.0, stat.avrU[0], 1e-12)
        assertEquals(3.0, stat.maxI[0], 1e-12)
        assertEquals(sqrt(6.5), stat.rmsI[0], 1e-12)
    }

    @Test
    fun `если все шаги неудачны статистика невозможна`() {
        val series = List(3) { 1.0.R }
        val track = trackWithHistory(sameForAllNodes(series), sameForAllNodes(series))
        track.histOk.addAll(listOf(false, false, false))
        assertThrows(IllegalStateException::class.java) {
            TrackStat(track, rmsWindow = 2)
        }
    }

    @Test
    fun `Data пишет CSV с заголовком и строкой на узел`(@TempDir tempDir: Path) {
        val series = List(6) { (it + 1).R }
        val track = trackWithHistory(sameForAllNodes(series), sameForAllNodes(series))
        val file = tempDir.resolve("stat.csv").toFile()
        Data(arrayOf(track)).write2csv(file.path, 0)

        assertTrue(file.exists())
        val lines = file.readLines()
        assertEquals(
            "meshNode,maxU,minU,arvU,skoU,posAvrU,exContactU,maxSU,minSU,maxI,rmsI",
            lines[0]
        )
        assertEquals(1 + mesh.size, lines.size)
        val first = lines[1].split(',')
        assertEquals("0", first[0])
        assertEquals("6.0", first[1])
        assertEquals("1.0", first[2])
        assertEquals("3.5", first[3])
        assertEquals("3.5", first[5])
        assertEquals("6.0", first[9])
        assertEquals(sqrt(18.0).toString(), first[10])
    }

    @Test
    fun `Data требует больше пяти мгновенных схем`() {
        val series = List(5) { 1.0.R }
        val track = trackWithHistory(sameForAllNodes(series), sameForAllNodes(series))
        assertThrows(Exception::class.java) { Data(arrayOf(track)) }
    }
}
