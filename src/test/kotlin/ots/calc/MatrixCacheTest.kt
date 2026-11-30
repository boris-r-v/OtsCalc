package ots.calc

import ots.complex.R
import ots.complex.complex
import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertNotEquals
import org.junit.jupiter.api.Assertions.assertSame
import org.junit.jupiter.api.DisplayName
import org.junit.jupiter.api.Test

@DisplayName("Кэш уникальных комплексных матриц")
class MatrixCacheTest {

    private fun identity2(): Matrix = arrayOf(
        arrayOf(1.0.R, 0.0.R),
        arrayOf(0.0.R, 1.0.R)
    )

    @Test
    fun `одинаковые матрицы получают один идентификатор`() {
        val cache = MatrixCache()
        val a = identity2()
        val b = identity2()
        assertEquals(cache.idOf(a), cache.idOf(b))
        assertEquals(1, cache.size)
    }

    @Test
    fun `разные матрицы получают разные идентификаторы`() {
        val cache = MatrixCache()
        val a = identity2()
        val b = arrayOf(
            arrayOf(2.0.R, 0.0.R),
            arrayOf(0.0.R, 1.0.R)
        )
        assertNotEquals(cache.idOf(a), cache.idOf(b))
        assertEquals(2, cache.size)
    }

    @Test
    fun `отрицательный ноль не создаёт дубликат`() {
        val cache = MatrixCache()
        val positive = arrayOf(
            arrayOf(0.0.R, 1.0.R),
            arrayOf(-0.0.R, complex(2.0, -0.0))
        )
        val negative = arrayOf(
            arrayOf(-0.0.R, 1.0.R),
            arrayOf(0.0.R, complex(2.0, 0.0))
        )
        assertEquals(cache.idOf(positive), cache.idOf(negative))
        assertEquals(1, cache.size)
    }

    @Test
    fun `get возвращает сохранённый оригинал`() {
        val cache = MatrixCache()
        val matrix = identity2()
        val id = cache.idOf(matrix)
        assertSame(matrix, cache.get(id))
    }

    @Test
    fun `size считает только уникальные матрицы`() {
        val cache = MatrixCache()
        repeat(5) { cache.idOf(identity2()) }
        cache.idOf(zeroMatrix(2))
        assertEquals(2, cache.size)
        assertEquals(2, cache.get(1).size)
    }
}
