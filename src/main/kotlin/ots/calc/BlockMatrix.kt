package ots.calc

import ots.complex.*

/**
 * Квадратная комплексная матрица порядка m.
 *
 * Используется для блочного решателя индуктивно связанных длинных линий.
 * Порядок матрицы равен числу контуров (рельсы + обратные провода) в одной сетке.
 */
internal typealias Matrix = Array<Array<Real>>

/** Нулевая матрица порядка [m]. */
internal fun zeroMatrix(m: Int): Matrix = Array(m) { Array(m) { 0.R } }

/** Единичная матрица порядка [m]. */
internal fun identityMatrix(m: Int): Matrix =
    Array(m) { i -> Array(m) { j -> if (i == j) 1.R else 0.R } }

/** Произведение матрицы на вектор. */
internal fun matVec(a: Matrix, v: Array<Real>): Array<Real> {
    val m = a.size
    require(v.size == m) { "Размер вектора ${v.size} не совпадает с порядком матрицы $m" }
    return Array(m) { i ->
        var sum = 0.R
        for (j in 0 until m) sum += a[i][j] * v[j]
        sum
    }
}

/** Произведение двух квадратных матриц. */
internal fun matMul(a: Matrix, b: Matrix): Matrix {
    val m = a.size
    require(a[0].size == b.size && b.size == b[0].size) { "Матрицы не согласованы по размеру" }
    val out = Array(m) { Array(m) { 0.R } }
    for (i in 0 until m) {
        for (j in 0 until m) {
            var sum = 0.R
            for (k in 0 until m) sum += a[i][k] * b[k][j]
            out[i][j] = sum
        }
    }
    return out
}

/** Разность матриц. */
internal fun matSub(a: Matrix, b: Matrix): Matrix {
    val m = a.size
    require(b.size == m && a[0].size == b[0].size) { "Матрицы должны быть одного порядка" }
    return Array(m) { i -> Array(m) { j -> a[i][j] - b[i][j] } }
}

/** Сумма матриц. */
internal fun matAdd(a: Matrix, b: Matrix): Matrix {
    val m = a.size
    require(b.size == m && a[0].size == b[0].size) { "Матрицы должны быть одного порядка" }
    return Array(m) { i -> Array(m) { j -> a[i][j] + b[i][j] } }
}

/** Матрица со знаком минус. */
internal fun negMatrix(a: Matrix): Matrix =
    Array(a.size) { i -> Array(a[i].size) { j -> -a[i][j] } }

/**
 * Обратная матрица.
 *
 * Для порядка 2...6 (число контуров в одной сетке) метод Гаусса-Жордана
 * с частичным выбором ведущего элемента более чем достаточен.
 *
 * @throws IllegalStateException если матрица вырождена или плохо обусловлена
 */
internal fun invertMatrix(a: Matrix): Matrix {
    val inv = findInvMatGaussJordan(a)
    if (inv.isEmpty()) {
        throw IllegalStateException(
            "Матрица полных погонных сопротивлений вырождена. " +
                "Проверьте исходные данные: собственные сопротивления контуров не должны быть нулевыми, " +
                "а взаимные сопротивления не должны делать матрицу Z необратимой."
        )
    }
    return inv
}
