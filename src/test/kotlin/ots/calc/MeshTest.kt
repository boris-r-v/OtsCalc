package ots.calc

import ots.complex.R
import ots.complex.complex
import ots.makeTrack
import org.junit.jupiter.api.Assertions.assertArrayEquals
import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertThrows
import org.junit.jupiter.api.DisplayName
import org.junit.jupiter.api.Test

@DisplayName("Сетка и её дискретизация")
class MeshTest {

    @Test
    fun `размер и координаты узлов`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        assertEquals(5, mesh.size)
        assertArrayEquals(doubleArrayOf(0.0, 0.5, 1.0, 1.5, 2.0), mesh.X.toDoubleArray(), 1e-12)
        assertEquals(1.5, mesh.get(3), 1e-12)
        assertArrayEquals(doubleArrayOf(1.0, 1.5), mesh.get(intArrayOf(2, 3)), 1e-12)
    }

    @Test
    fun `поиск ближайшего узла`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        assertEquals(0, mesh.findNearIndexOverMesh(0.0))
        assertEquals(0, mesh.findNearIndexOverMesh(0.24))
        assertEquals(1, mesh.findNearIndexOverMesh(0.25))
        assertEquals(2, mesh.findNearIndexOverMesh(1.0))
        assertEquals(3, mesh.findNearIndexOverMesh(1.26))
        assertEquals(4, mesh.findNearIndexOverMesh(2.0))
    }

    @Test
    fun `координата вне сетки отвергается`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        assertThrows(TrackOutOfMeshException::class.java) { mesh.findNearIndexOverMesh(-0.01) }
        assertThrows(TrackOutOfMeshException::class.java) { mesh.findNearIndexOverMesh(2.01) }
        assertThrows(TrackOutOfMeshException::class.java) { mesh.find2nearIndexOverMesh(-0.01) }
        assertThrows(TrackOutOfMeshException::class.java) { mesh.find2nearIndexOverMesh(2.01) }
    }

    @Test
    fun `два ближайших узла`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        assertArrayEquals(intArrayOf(0, 1), mesh.find2nearIndexOverMesh(0.1))
        assertArrayEquals(intArrayOf(2, 2), mesh.find2nearIndexOverMesh(1.0))
        assertArrayEquals(intArrayOf(2, 3), mesh.find2nearIndexOverMesh(1.2))
        assertArrayEquals(intArrayOf(3, 4), mesh.find2nearIndexOverMesh(1.9))
        assertArrayEquals(intArrayOf(4, 4), mesh.find2nearIndexOverMesh(2.0))
    }

    @Test
    fun `одно значение распределяется по всей сетке`() {
        val mesh = Mesh(0.0, 10.0, 1.0)
        val values = mesh.distributeFunctionOverMesh(arrayOf(PV(0.0, 3.0.R)))
        assertEquals(mesh.size, values.size)
        values.forEach { assertEquals(3.0, it.re, 0.0) }
    }

    @Test
    fun `таблица значений распределяется ступенями`() {
        val mesh = Mesh(0.0, 10.0, 1.0)
        val values = mesh.distributeFunctionOverMesh(
            arrayOf(PV(0.0, 1.0.R), PV(5.0, 2.0.R))
        )
        assertEquals(1.0, values[0].re, 0.0)
        for (i in 1..10) {
            assertEquals(2.0, values[i].re, 0.0, "узел $i")
        }
    }

    @Test
    fun `последняя строка таблицы действует до конца сетки`() {
        val mesh = Mesh(0.0, 10.0, 1.0)
        val values = mesh.distributeFunctionOverMesh(
            arrayOf(PV(0.0, 1.0.R), PV(5.0, 2.0.R), PV(8.0, 3.0.R))
        )
        assertEquals(1.0, values[0].re, 0.0)
        for (i in 1..5) assertEquals(2.0, values[i].re, 0.0, "узел $i")
        for (i in 6..10) assertEquals(3.0, values[i].re, 0.0, "узел $i")
    }

    @Test
    fun `точка таблицы вне сетки отвергается`() {
        val mesh = Mesh(0.0, 10.0, 1.0)
        assertThrows(TrackOutOfMeshException::class.java) {
            mesh.distributeFunctionOverMesh(
                arrayOf(PV(-1.0, 1.0.R), PV(5.0, 2.0.R))
            )
        }
    }

    @Test
    fun `некорректные границы сетки отвергаются`() {
        assertThrows(Exception::class.java) { Mesh(2.0, 2.0, 0.5) }
        assertThrows(Exception::class.java) { Mesh(3.0, 2.0, 0.5) }
        assertThrows(Exception::class.java) { Mesh(0.0, 0.5, 0.5) }
    }

    @Test
    fun `трёхдиагональная матрица однородной линии`() {
        val mesh = Mesh(0.0, 10.0, 1.0)
        val track = makeTrack("T", mesh, r = arrayOf(PV(0.0, 0.1.R)), rp = arrayOf(PV(0.0, 10.0.R)))
        val (dw, diag, up) = mesh.create3diagMatrixBand(track)
        val n = mesh.size
        assertEquals(n, diag.size)
        assertEquals(11.05, diag[0].re, 1e-12)
        assertEquals(11.05, diag[n - 1].re, 1e-12)
        for (i in 1 until n - 1) assertEquals(20.1, diag[i].re, 1e-12, "узел $i")
        assertEquals(0.0, up[0].re, 0.0)
        assertEquals(0.0, dw[n - 1].re, 0.0)
        for (i in 0 until n - 1) {
            assertEquals(-10.0, dw[i].re, 1e-12, "нижняя диагональ $i")
            assertEquals(-10.0, up[i + 1].re, 1e-12, "верхняя диагональ ${i + 1}")
        }
    }

    @Test
    fun `трёхдиагональная матрица симметрична`() {
        val mesh = Mesh(0.0, 4.0, 0.5)
        val track = makeTrack(
            "T",
            mesh,
            r = arrayOf(PV(0.0, complex(0.1, 0.5)), PV(2.0, complex(0.2, 0.6))),
            rp = arrayOf(PV(0.0, 10.0.R)),
            Rtch = arrayOf(PV(1.0, complex(0.05, 0.0)))
        )
        val (dw, diag, up) = mesh.create3diagMatrixBand(track)
        for (i in 0 until diag.size - 1) {
            assertEquals(dw[i].re, up[i + 1].re, 1e-12, "сегмент $i, re")
            assertEquals(dw[i].im, up[i + 1].im, 1e-12, "сегмент $i, im")
        }
    }

    @Test
    fun `ЗАЗ добавляет проводимость в главную диагональ`() {
        val mesh = Mesh(0.0, 10.0, 1.0)
        val without = makeTrack("A", mesh, r = arrayOf(PV(0.0, 0.1.R)), rp = arrayOf(PV(0.0, 10.0.R)))
        val withZaz = makeTrack(
            "B",
            mesh,
            r = arrayOf(PV(0.0, 0.1.R)),
            rp = arrayOf(PV(0.0, 10.0.R)),
            zaz = arrayOf(PV(5.0, 2.0.R))
        )
        val base = mesh.create3diagMatrixBand(without)[1][5].re
        val added = mesh.create3diagMatrixBand(withZaz)[1][5].re
        assertEquals(0.5, added - base, 1e-12)
    }

    @Test
    fun `сосредоточенное сопротивление меняет диагонали`() {
        val mesh = Mesh(0.0, 10.0, 1.0)
        val track = makeTrack(
            "T",
            mesh,
            r = arrayOf(PV(0.0, 0.1.R)),
            rp = arrayOf(PV(0.0, 10.0.R)),
            Rtch = arrayOf(PV(0.0, 0.1.R))
        )
        val (dw, diag, up) = mesh.create3diagMatrixBand(track)
        // r0 = 0.1 (рельс) + 0.1 (Rtch) = 0.2 Ом.
        assertEquals(6.05, diag[0].re, 1e-12)
        assertEquals(-5.0, dw[0].re, 1e-12)
        assertEquals(-5.0, up[1].re, 1e-12)
    }
}
