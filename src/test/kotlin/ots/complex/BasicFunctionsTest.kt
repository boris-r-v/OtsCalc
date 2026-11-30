package ots.complex

import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertTrue
import org.junit.jupiter.api.DisplayName
import org.junit.jupiter.api.Test
import kotlin.math.PI

@DisplayName("Базовые функции комплексного анализа")
class BasicFunctionsTest {

    private fun assertComplex(expected: Complex, actual: Complex, tol: Double = 1e-12) {
        assertEquals(expected.re, actual.re, tol, "действительная часть")
        assertEquals(expected.im, actual.im, tol, "мнимая часть")
    }

    @Test
    fun `экспонента от мнимой единицы`() {
        assertComplex(complex(-1.0, 0.0), exp(I * PI), 1e-12)
        assertComplex(complex(1.0, 0.0), exp(ZERO), 1e-12)
    }

    @Test
    fun `логарифм и экспонента взаимно обратны`() {
        for (z in listOf(
            complex(1.0, 0.0),
            complex(0.0, 1.0),
            complex(-2.0, 0.0),
            complex(3.0, -4.0)
        )) {
            assertComplex(z, exp(ln(z)), 1e-12)
        }
    }

    @Test
    fun `корень в квадрате даёт исходное число`() {
        for (z in listOf(
            complex(4.0, 0.0),
            complex(-4.0, 0.0),
            complex(0.0, 4.0),
            complex(3.0, 4.0)
        )) {
            assertComplex(z, sqrt(z) * sqrt(z), 1e-12)
        }
        assertComplex(ZERO, sqrt(ZERO))
    }

    @Test
    fun `синус и косинус удовлетворяют основному тождеству`() {
        for (z in listOf(complex(0.0, 0.0), complex(1.0, 2.0), complex(-0.5, 1.5))) {
            assertComplex(ONE, sin(z) * sin(z) + cos(z) * cos(z), 1e-12)
        }
    }

    @Test
    fun `степень`() {
        assertComplex(complex(8.0, 0.0), pow(2.0, complex(3.0, 0.0)), 1e-12)
        assertComplex(ONE, pow(5.0, ZERO), 1e-12)
        assertComplex(ZERO, pow(0.0, complex(2.0, 0.0)), 1e-12)
        assertTrue(pow(-2.0, complex(2.0, 0.0)).isNaN())
    }

    @Test
    fun `особые точки`() {
        assertTrue(ln(ZERO).isNaN())
        assertTrue(ln(INF).isNaN())
        assertTrue(exp(NaN).isNaN())
        assertTrue(exp(INF).isNaN())
        assertTrue(sin(NaN).isNaN())
        assertTrue(cos(INF).isNaN())
        assertTrue(sqrt(NaN).isNaN())
    }
}
