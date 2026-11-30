package ots.complex

import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertFalse
import org.junit.jupiter.api.Assertions.assertNotEquals
import org.junit.jupiter.api.Assertions.assertTrue
import org.junit.jupiter.api.DisplayName
import org.junit.jupiter.api.Test
import kotlin.math.PI
import kotlin.math.atan2

@DisplayName("Комплексная арифметика")
class ComplexTest {

    private fun assertComplex(expected: Complex, actual: Complex, tol: Double = 1e-12) {
        assertEquals(expected.re, actual.re, tol, "действительная часть")
        assertEquals(expected.im, actual.im, tol, "мнимая часть")
    }

    @Test
    fun `сложение и вычитание`() {
        val z = complex(3.0, 4.0)
        val w = complex(1.0, -2.0)
        assertComplex(complex(4.0, 2.0), z + w)
        assertComplex(complex(2.0, 6.0), z - w)
        assertComplex(complex(4.0, 4.0), z + 1.0)
        assertComplex(complex(2.0, 4.0), z - 1.0)
        assertComplex(complex(2.0, -2.0), 1.0 + w)
        assertComplex(complex(-2.0, -4.0), 1.0 - z)
    }

    @Test
    fun `умножение и деление`() {
        val z = complex(3.0, 4.0)
        val w = complex(1.0, -2.0)
        // (3+4i)(1-2i) = 11 - 2i
        assertComplex(complex(11.0, -2.0), z * w)
        assertComplex(complex(6.0, 8.0), z * 2.0)
        assertComplex(complex(1.5, 2.0), z / 2.0)
        assertComplex(z, (z * w) / w)
        assertComplex(z, (z / w) * w)
    }

    @Test
    fun `деление на ноль даёт бесконечность или NaN`() {
        assertTrue((1.0.R / 0.0.R).isInfinite())
        assertTrue((ZERO / ZERO).isNaN())
        assertTrue((1.0.R / 0.0).isInfinite())
        assertTrue((ZERO / 0.0).isNaN())
    }

    @Test
    fun `модуль и аргумент`() {
        val z = complex(3.0, 4.0)
        assertEquals(5.0, z.mod, 1e-12)
        assertEquals(atan2(4.0, 3.0), z.arg, 1e-12)
        assertEquals(PI, complex(-1.0, 0.0).arg, 1e-12)
        assertEquals(-PI / 2, complex(0.0, -1.0).arg, 1e-12)
        assertEquals(PI / 2, complex(0.0, 1.0).arg, 1e-12)
        assertEquals(0.0, ZERO.arg, 0.0)
        assertTrue(NaN.arg.isNaN())
        assertTrue(INF.arg.isNaN())
    }

    @Test
    fun `сопряжение и унарный минус`() {
        val z = complex(3.0, -4.0)
        assertComplex(complex(3.0, 4.0), z.conj())
        assertComplex(complex(3.0, 4.0), !z)
        assertComplex(complex(-3.0, 4.0), -z)
        assertComplex(ZERO, -ZERO)
        assertTrue((-INF).isInfinite())
        assertTrue((-NaN).isNaN())
    }

    @Test
    fun `zeroSnap обнуляет только малые части`() {
        assertComplex(ZERO, complex(1e-14, -2e-13).zeroSnap())
        assertComplex(complex(1e-12, -1e-12), complex(1e-12, -1e-12).zeroSnap())
        assertComplex(complex(0.0, 1e-12), complex(1e-13, 1e-12).zeroSnap())
    }

    @Test
    fun `equals считает 0_0 и -0_0 равными`() {
        assertEquals(DefaultComplex(0.0, 0.0), DefaultComplex(-0.0, 0.0))
        assertEquals(DefaultComplex(0.0, 0.0), DefaultComplex(0.0, -0.0))
        assertEquals(DefaultComplex(0.0, 0.0), DefaultComplex(-0.0, -0.0))
        assertNotEquals(DefaultComplex(0.0, 0.0), DefaultComplex(0.0, 1.0))
    }

    @Test
    fun `hashCode согласован с equals для отрицательного нуля`() {
        assertEquals(
            DefaultComplex(0.0, 0.0).hashCode(),
            DefaultComplex(-0.0, -0.0).hashCode()
        )
        assertEquals(
            DefaultComplex(1.5, 0.0).hashCode(),
            DefaultComplex(1.5, -0.0).hashCode()
        )
    }

    @Test
    fun `разбор строки и обратное представление`() {
        assertComplex(complex(3.0, 4.0), DefaultComplex("3.0+4.0i"))
        assertComplex(complex(3.0, -4.0), DefaultComplex("3.0-4.0i"))
        assertComplex(complex(0.0, 1.0), DefaultComplex("i"))
        assertComplex(complex(0.0, -1.0), DefaultComplex("-i"))
        assertComplex(complex(-2.0, 0.0), DefaultComplex("-2.0"))
        assertComplex(INF, DefaultComplex("Infinity"))
        assertComplex(NaN, DefaultComplex("NaN"))
    }

    @Test
    fun `строковое представление`() {
        assertEquals("2.5+3.0i", complex(2.5, 3.0).asString())
        assertEquals("2.5-3.0i", complex(2.5, -3.0).asString())
        assertEquals("i", complex(0.0, 1.0).asString())
        assertEquals("-i", complex(0.0, -1.0).asString())
        assertEquals("0.0", ZERO.asString())
        assertEquals("NaN", NaN.asString())
        assertEquals("Infinity", INF.asString())
    }

    @Test
    fun `экспоненциальная форма`() {
        assertComplex(complex(0.0, 2.0), complexExpRad(2.0, PI / 2), 1e-12)
        assertComplex(complex(2.0, 0.0), complexExpRad(2.0, 0.0), 1e-12)
        assertComplex(complex(-2.0, 0.0), complexExpRad(2.0, PI), 1e-12)
        // complexExp принимает угол в градусах.
        assertComplex(complex(0.0, 2.0), complexExp(2.0, 90.0), 1e-12)
    }

    @Test
    fun `бесконечность и NaN в арифметике`() {
        assertTrue((INF + 1.0.R).isInfinite())
        assertTrue((INF - INF).isNaN())
        assertTrue((INF * ZERO).isNaN())
        assertTrue((INF / INF).isNaN())
        assertTrue((1.0.R / INF).isZero())
        assertTrue((NaN + 1.0.R).isNaN())
        assertTrue((NaN * 1.0.R).isNaN())
        assertFalse(ZERO.isInfinite())
        assertTrue(ZERO.isZero())
    }
}
