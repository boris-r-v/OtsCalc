package ots.calc

/**
 * Хранилище уникальных комплексных матриц.
 *
 * Исходные данные (погонные сопротивления путей и взаимные сопротивления)
 * задаются таблицами вдоль пути и часто постоянны на целых участках.
 * Поэтому одну и ту же матрицу Z (или обратную ей Y) не нужно хранить
 * и обращать в каждом узле/сегменте сетки.
 *
 * Класс сопоставляет каждой матрице целочисленный идентификатор.
 * В решателе хранятся только идентификаторы по узлам/сегментам и таблица
 * уникальных матриц. Это и есть требуемое "несколько оригиналов со ссылками".
 */
internal class MatrixCache {
    private val index = HashMap<List<Real>, Int>()
    private val storage = ArrayList<Matrix>()

    /** Количество уникальных матриц в хранилище. */
    val size: Int get() = storage.size

    /**
     * Возвращает идентификатор матрицы [matrix], добавляя её в хранилище,
     * если такая матрица ещё не встречалась.
     */
    fun idOf(matrix: Matrix): Int {
        val key = ArrayList<Real>(matrix.size * matrix.size)
        for (row in matrix) key.addAll(row.toList())
        return index.getOrPut(key) {
            storage.add(matrix)
            storage.size - 1
        }
    }

    /** Матрица по её идентификатору. */
    fun get(id: Int): Matrix = storage[id]
}
