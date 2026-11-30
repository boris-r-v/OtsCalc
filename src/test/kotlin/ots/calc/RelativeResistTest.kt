package ots.calc

import ots.complex.R
import ots.complex.complex
import ots.makeTrack
import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertThrows
import org.junit.jupiter.api.DisplayName
import org.junit.jupiter.api.Test

@DisplayName("Взаимные сопротивления путей")
class RelativeResistTest {

    @Test
    fun `без данных возвращается массив нулей`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        val t1 = makeTrack("T1", mesh)
        val t2 = makeTrack("T2", mesh)
        val values = RelativeResist().get(mesh, t1, t2)
        assertEquals(mesh.size, values.size)
        values.forEach { assertEquals(0.0, it.mod, 0.0) }
    }

    @Test
    fun `взаимное сопротивление читается в обоих направлениях`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        val t1 = makeTrack("T1", mesh)
        val t2 = makeTrack("T2", mesh)
        val relres = RelativeResist()
        relres.set(
            MeshRelativeResist(
                mutableMapOf(MRRKey(t1, t2) to arrayOf(PV(0.0, complex(0.05, 0.3))))
            )
        )
        val forward = relres.get(mesh, t1, t2)
        val backward = relres.get(mesh, t2, t1)
        assertEquals(mesh.size, forward.size)
        for (i in forward.indices) {
            assertEquals(forward[i].re, backward[i].re, 0.0)
            assertEquals(forward[i].im, backward[i].im, 0.0)
        }
        assertEquals(0.05, forward[0].re, 0.0)
        assertEquals(0.3, forward[0].im, 0.0)
    }

    @Test
    fun `отсутствующая пара путей отвергается`() {
        val mesh = Mesh(0.0, 2.0, 0.5)
        val t1 = makeTrack("T1", mesh)
        val t2 = makeTrack("T2", mesh)
        val t3 = makeTrack("T3", mesh)
        val relres = RelativeResist()
        relres.set(
            MeshRelativeResist(
                mutableMapOf(MRRKey(t1, t2) to arrayOf(PV(0.0, 0.1.R)))
            )
        )
        assertThrows(Exception::class.java) { relres.get(mesh, t1, t3) }
    }

    @Test
    fun `пути из разных сеток не могут иметь взаимное сопротивление`() {
        val mesh1 = Mesh(0.0, 2.0, 0.5)
        val mesh2 = Mesh(0.0, 2.0, 0.5)
        val t1 = makeTrack("T1", mesh1)
        val t2 = makeTrack("T2", mesh2)
        assertThrows(Exception::class.java) {
            MeshRelativeResist(
                mutableMapOf(MRRKey(t1, t2) to arrayOf(PV(0.0, 0.1.R)))
            )
        }
    }

    @Test
    fun `для каждой сетки задаётся свой набор сопротивлений`() {
        val mesh1 = Mesh(0.0, 2.0, 0.5)
        val mesh2 = Mesh(0.0, 2.0, 0.5)
        val t1 = makeTrack("T1", mesh1)
        val t2 = makeTrack("T2", mesh1)
        val t3 = makeTrack("T3", mesh2)
        val t4 = makeTrack("T4", mesh2)
        val relres = RelativeResist()
        relres.set(
            MeshRelativeResist(
                mutableMapOf(MRRKey(t1, t2) to arrayOf(PV(0.0, complex(0.1, 0.2))))
            )
        )
        relres.set(
            MeshRelativeResist(
                mutableMapOf(MRRKey(t3, t4) to arrayOf(PV(0.0, complex(0.3, 0.4))))
            )
        )
        assertEquals(0.1, relres.get(mesh1, t1, t2)[0].re, 0.0)
        assertEquals(0.2, relres.get(mesh1, t1, t2)[0].im, 0.0)
        assertEquals(0.3, relres.get(mesh2, t3, t4)[0].re, 0.0)
        assertEquals(0.4, relres.get(mesh2, t3, t4)[0].im, 0.0)
    }

    @Test
    fun `пустая таблица отвергается`() {
        assertThrows(NoSuchElementException::class.java) {
            MeshRelativeResist(mutableMapOf())
        }
    }
}
