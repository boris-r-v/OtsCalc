package ru.vniizht.asuterkortes.collab.usurt.rtn.verification

import org.apache.commons.math3.complex.Complex
import java.io.FileNotFoundException
import kotlin.math.abs
import kotlin.math.max

/** Общие операции для сравнения с COMSOL. */
object ComsolSupport {

    data class ErrorStats(
        val maxAbs: Double,
        val meanAbs: Double,
        val maxPercent: Double,
        val meanPercent: Double
    )

    class Reference(val x: DoubleArray, val columns: Map<String, DoubleArray>) {
        operator fun get(name: String): DoubleArray =
            columns[name] ?: error("В CSV нет колонки $name")
    }

    fun readReference(name: String): Reference {
        val stream = ComsolSupport::class.java.getResourceAsStream("/comsol/$name")
            ?: throw FileNotFoundException("/comsol/$name")
        val lines = stream.bufferedReader(Charsets.UTF_8).readLines().filter { it.isNotBlank() }
        check(lines.size >= 2) { "Пустой файл COMSOL: $name" }
        val header = lines.first().split(',').map { it.trim() }
        val rows = lines.drop(1).map { line -> line.split(',').map { it.trim().toDouble() } }
        val x = DoubleArray(rows.size) { rows[it][0] }
        val columns = header.drop(1).mapIndexed { index, column ->
            column to DoubleArray(rows.size) { rows[it][index + 1] }
        }.toMap()
        return Reference(x, columns)
    }

    fun stats(reference: DoubleArray, calculated: DoubleArray): ErrorStats {
        require(reference.size == calculated.size) {
            "Размеры не совпадают: COMSOL ${reference.size}, Kotlin ${calculated.size}"
        }
        var maxAbs = 0.0
        var sumAbs = 0.0
        var refMax = 0.0
        var count = 0
        for (i in reference.indices) {
            if (!reference[i].isFinite() || !calculated[i].isFinite()) continue
            val d = abs(reference[i] - calculated[i])
            maxAbs = max(maxAbs, d)
            sumAbs += d
            refMax = max(refMax, abs(reference[i]))
            count++
        }
        check(count > 0) { "Нет конечных точек для сравнения" }
        val meanAbs = sumAbs / count
        val scale = if (refMax > 0.0) refMax else 1.0
        return ErrorStats(maxAbs, meanAbs, maxAbs / scale * 100.0, meanAbs / scale * 100.0)
    }

    /** Решение комплексной СЛАУ A*x = b методом Гаусса с выбором ведущего элемента. */
    fun solve(a0: Array<Array<Complex>>, b0: Array<Complex>): Array<Complex> {
        val n = b0.size
        val a = Array(n) { i -> a0[i].copyOf() }
        val b = b0.copyOf()
        for (col in 0 until n) {
            var pivot = col
            for (row in col + 1 until n) {
                if (a[row][col].abs() > a[pivot][col].abs()) pivot = row
            }
            require(a[pivot][col].abs() > 1e-14) { "Матрица вырождена" }
            if (pivot != col) {
                val t = a[col]; a[col] = a[pivot]; a[pivot] = t
                val tb = b[col]; b[col] = b[pivot]; b[pivot] = tb
            }
            val p = a[col][col]
            for (j in col until n) a[col][j] = a[col][j].divide(p)
            b[col] = b[col].divide(p)
            for (row in 0 until n) {
                if (row == col) continue
                val f = a[row][col]
                if (f.abs() == 0.0) continue
                for (j in col until n) {
                    a[row][j] = a[row][j].subtract(a[col][j].multiply(f))
                }
                b[row] = b[row].subtract(b[col].multiply(f))
            }
        }
        return b
    }
}
