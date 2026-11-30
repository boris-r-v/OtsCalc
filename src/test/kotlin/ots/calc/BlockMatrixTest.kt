package ots.calc

import ots.complex.*
import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertThrows
import org.junit.jupiter.api.DisplayName
import org.junit.jupiter.api.Test

@DisplayName("Блочные комплексные матрицы")
class BlockMatrixTest {

    private fun m(vararg rows: Array<Complex>): Matrix = arrayOf(*rows)

    private fun assertMatrixEquals(expected: Matrix, actual: Matrix, tol: Double = 1e-12) {
        assertEquals(expected.size, actual.size, "число строк")
        for (i in expected.indices) {
            assertEquals(expected[i].size, actual[i].size, "длина строки $i")
            for (j in expected[i].indices) {
                assertEquals(expected[i][j].re, actual[i][j].re, tol, "[$i][$j].re")
                assertEquals(expected[i][j].im, actual[i][j].im, tol, "[$i][$j].im")
            }
        }
    }

    private fun assertIdentity(actual: Matrix, tol: Double = 1e-12) {
        assertMatrixEquals(identityMatrix(actual.size), actual, tol)
    }

    @Test
    fun `умножение на единичную матрицу`() {
        val a = m(
            arrayOf(1.0.R, 2.0.I),
            arrayOf(complex(3.0, -1.0), 4.0.R)
        )
        assertMatrixEquals(a, matMul(a, identityMatrix(2)))
        assertMatrixEquals(a, matMul(identityMatrix(2), a))
        assertEquals(2, a.size)
    }

    @Test
    fun `умножение матрицы на вектор`() {
        val a = m(
            arrayOf(1.0.R, 2.0.R),
            arrayOf(3.0.R, 4.0.R)
        )
        val v = arrayOf(5.0.R, 6.0.R)
        val out = matVec(a, v)
        assertEquals(17.0, out[0].re, 1e-12)
        assertEquals(39.0, out[1].re, 1e-12)
    }

    @Test
    fun `умножение ассоциативно`() {
        val a = m(
            arrayOf(1.0.R, 2.0.I),
            arrayOf(complex(3.0, -1.0), 4.0.R)
        )
        val b = m(
            arrayOf(complex(0.5, 0.5), 1.0.R),
            arrayOf(2.0.R, complex(1.0, -3.0))
        )
        val c = m(
            arrayOf(1.0.R, 0.0.R),
            arrayOf(complex(0.0, 2.0), 3.0.R)
        )
        assertMatrixEquals(matMul(matMul(a, b), c), matMul(a, matMul(b, c)))
    }

    @Test
    fun `сложение и вычитание взаимно обратны`() {
        val a = m(
            arrayOf(1.0.R, 2.0.I),
            arrayOf(complex(3.0, -1.0), 4.0.R)
        )
        val b = m(
            arrayOf(complex(0.5, 0.5), 1.0.R),
            arrayOf(2.0.R, complex(1.0, -3.0))
        )
        assertMatrixEquals(a, matSub(matAdd(a, b), b))
        assertMatrixEquals(a, matAdd(matSub(a, b), b))
    }

    @Test
    fun `обратная матрица для порядков 2 и 4`() {
        val a2 = m(
            arrayOf(complex(2.0, 1.0), complex(1.0, -1.0)),
            arrayOf(complex(1.0, 2.0), complex(3.0, 0.5))
        )
        assertIdentity(matMul(a2, invertMatrix(a2)))

        val a4 = m(
            arrayOf(complex(4.0, 1.0), 1.0.R, 0.5.I, 0.0.R),
            arrayOf(1.0.R, complex(3.0, -2.0), 1.0.R, 0.5.R),
            arrayOf(0.5.I, 1.0.R, complex(5.0, 1.0), 1.0.R),
            arrayOf(0.0.R, 0.5.R, 1.0.R, complex(2.0, -1.0))
        )
        assertIdentity(matMul(a4, invertMatrix(a4)), 1e-11)
    }

    @Test
    fun `вырожденная матрица отвергается`() {
        val zero = zeroMatrix(2)
        assertThrows(IllegalStateException::class.java) { invertMatrix(zero) }

        val duplicateRows = m(
            arrayOf(1.0.R, 2.0.R),
            arrayOf(1.0.R, 2.0.R)
        )
        assertThrows(IllegalStateException::class.java) { invertMatrix(duplicateRows) }
    }

    @Test
    fun `почти вырожденная матрица отвергается`() {
        val almostSingular = m(arrayOf(complex(1e-12, 0.0)))
        assertThrows(IllegalStateException::class.java) { invertMatrix(almostSingular) }
    }

    @Test
    fun `несовпадение размеров отвергается`() {
        val a = m(arrayOf(1.0.R, 2.0.R), arrayOf(3.0.R, 4.0.R))
        assertThrows(IllegalArgumentException::class.java) {
            matVec(a, arrayOf(1.0.R))
        }
        assertThrows(IllegalArgumentException::class.java) {
            matMul(a, m(arrayOf(1.0.R, 2.0.R)))
        }
        assertThrows(IllegalArgumentException::class.java) {
            matAdd(a, m(arrayOf(1.0.R)))
        }
    }
}
