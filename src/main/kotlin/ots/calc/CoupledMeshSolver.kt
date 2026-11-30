package ots.calc

import ots.complex.*

/**
 * Прямой решатель группы индуктивно связанных длинных линий одной сетки.
 *
 * Физическая постановка:
 *
 *     dU/dx = E_кс - Z * I
 *     dI/dx = -G * U + j
 *
 * где Z - матрица полных погонных сопротивлений контуров (диагональ -
 * собственные сопротивления, вне диагонали - взаимные), G = diag(1/rp).
 *
 * Из первого уравнения I = Z^-1 * (E_кс - dU/dx), поэтому дискретизация
 * МКР даёт блочно-трёхдиагональную СЛАУ с блоками m x m:
 *
 *     -Y_{i-1/2} U_{i-1} + (Y_{i-1/2} + Y_{i+1/2} + D_i) U_i -
 *      - Y_{i+1/2} U_{i+1} = B_i + источник,
 *
 *     Y_{i+1/2} = (0.5 * (Z_i + Z_{i+1}) * dX)^-1.
 *
 * Это прямое решение той же системы, которую старый итерационный алгоритм
 * пытался решить через rlU и krlU. Итерации и подбор krlU здесь не нужны.
 *
 * Матрицы Z и Y зависят только от продольных параметров и не меняются от
 * мгновенной схемы. Поэтому они обращаются один раз при создании решателя,
 * а одинаковые матрицы хранятся в [MatrixCache] в единственном экземпляре.
 * На каждую мгновенную схему выполняется только прямая/обратная подстановка.
 */
internal class CoupledMeshSolver(
    private val mesh: Mesh,
    private val tracks: List<Track>,
    relres: RelativeResist
) {
    private val m = tracks.size
    private val n = mesh.size
    private val dX = mesh.dX

    /** Идентификаторы уникальных матриц Z в узлах сетки. */
    private val nodeZId: IntArray

    /** Идентификаторы уникальных обратных матриц Y на сегментах. */
    private val segYId: IntArray

    private val zCache = MatrixCache()
    private val yCache = MatrixCache()

    /** Проводимости утечки в узлах (диагональ блока D_i), См. */
    private val dShunt: Array<Array<Real>>

    /** Обратные матрицы диагональных блоков после прямой прогонки. */
    private val dpInv: Array<Matrix>

    /** Множители блочной прогонки M_i = -Y_left * DpInv_{i-1}. */
    private val mult: Array<Matrix>

    /** Токи сегментов после последнего расчёта, [сегмент][линия]. */
    private var lastSegI: Array<Array<Real>> = emptyArray()

    /** Количество уникальных матриц Z (для диагностики/тестов). */
    val uniqueZCount: Int get() = zCache.size

    /** Количество уникальных матриц Y (для диагностики/тестов). */
    val uniqueYCount: Int get() = yCache.size

    init {
        require(m > 0) { "В сетке нет ни одного пути" }
        require(tracks.all { it.mesh === mesh }) { "Все пути группы должны принадлежать одной сетке" }

        // Распределённые по узлам параметры линий.
        val rDs = Array(m) { mesh.distributeFunctionOverMesh(tracks[it].r) }
        val rpDs = Array(m) { mesh.distributeFunctionOverMesh(tracks[it].rp) }

        // 1. Матрицы Z в узлах. Одинаковые матрицы хранятся один раз.
        nodeZId = IntArray(n)
        for (i in 0 until n) {
            val z = Array(m) { a -> Array(m) { b -> if (a == b) rDs[a][i] else 0.R } }
            for (a in 0 until m) {
                for (b in a + 1 until m) {
                    val mutual = relres.get(mesh, tracks[a], tracks[b])[i]
                    z[a][b] = mutual
                    z[b][a] = mutual
                }
            }
            nodeZId[i] = zCache.idOf(z)
        }

        // 2. Сосредоточенные сопротивления в рельсах, отнесённые к сегментам.
        val rTch = Array(m) { Array(n - 1) { 0.R } }
        for (a in 0 until m) {
            for (pv in tracks[a].Rtch) {
                val index = mesh.find2nearIndexOverMesh(pv.point)[0].coerceIn(0, n - 2)
                rTch[a][index] += pv.value
            }
        }

        // 3. Обратные матрицы Y на сегментах. Тоже с дедупликацией:
        //    на однородных участках все сегменты ссылаются на одну матрицу.
        segYId = IntArray(n - 1)
        for (s in 0 until n - 1) {
            val z1 = zCache.get(nodeZId[s])
            val z2 = zCache.get(nodeZId[s + 1])
            val zSeg = Array(m) { a ->
                Array(m) { b ->
                    (z1[a][b] + z2[a][b]) * (0.5 * dX)
                }
            }
            for (a in 0 until m) zSeg[a][a] += rTch[a][s]
            segYId[s] = yCache.idOf(invertMatrix(zSeg))
        }

        // 4. Проводимости утечки в узлах.
        dShunt = Array(n) { i ->
            Array(m) { a ->
                val halfCell = if (i == 0 || i == n - 1) 0.5 else 1.0
                var sh = halfCell * dX / rpDs[a][i]
                // Заземлители (ЗАЗ) в узле.
                for (pv in tracks[a].zaz) {
                    if (mesh.findNearIndexOverMesh(pv.point) == i) sh += 1 / pv.value
                }
                // Волновые сопротивления на границах.
                if (i == 0) sh += 1 / tracks[a].Rv0
                if (i == n - 1) sh += 1 / tracks[a].Rvn
                sh
            }
        }

        // 5. Блочная прогонка: LU-факторизация, не зависящая от мгновенной схемы.
        dpInv = Array(n) { zeroMatrix(m) }
        mult = Array(n) { zeroMatrix(m) }
        dpInv[0] = invertMatrix(diagonalBlock(0))
        for (i in 1 until n) {
            val yLeft = yCache.get(segYId[i - 1])
            // M_i = -Y_left * DpInv_{i-1}
            val yDp = matMul(yLeft, dpInv[i - 1])
            mult[i] = negMatrix(yDp)
            // Dp_i = D_i - M_i * (-Y_left) = D_i - Y_left * DpInv * Y_left
            val dp = matSub(diagonalBlock(i), matMul(yDp, yLeft))
            dpInv[i] = invertMatrix(dp)
        }
    }

    /**
     * Диагональный блок D_i полной блочно-трёхдиагональной матрицы.
     * Включает проводимости утечки и соседние сегментные матрицы Y.
     */
    private fun diagonalBlock(i: Int): Matrix = Array(m) { a ->
        Array(m) { b ->
            var value = if (a == b) dShunt[i][a] else 0.R
            if (i > 0) value += yCache.get(segYId[i - 1])[a][b]
            if (i < n - 1) value += yCache.get(segYId[i])[a][b]
            value
        }
    }

    /**
     * Правая часть системы: узловые токи из vectorB плюс распределённая ЭДС
     * от контактной сети. В отличие от старого алгоритма ЭДС входит как
     * Y * E * dX, поэтому наведёнка от КС в одной линии создаёт токи во всех
     * индуктивно связанных контурах.
     */
    private fun buildRhs(kclU: Real): Array<Array<Real>> {
        val rhs = Array(n) { i -> Array(m) { a -> tracks[a].vectorB[i] } }
        for (i in 0 until n) {
            val add = Array(m) { 0.R }
            if (i > 0) {
                val y = yCache.get(segYId[i - 1])
                val e = Array(m) { b ->
                    (tracks[b].clU[i - 1] + tracks[b].clU[i]) * (0.5 * dX) * kclU
                }
                for (a in 0 until m) for (b in 0 until m) add[a] += y[a][b] * e[b]
            }
            if (i < n - 1) {
                val y = yCache.get(segYId[i])
                val e = Array(m) { b ->
                    (tracks[b].clU[i] + tracks[b].clU[i + 1]) * (0.5 * dX) * kclU
                }
                for (a in 0 until m) for (b in 0 until m) add[a] -= y[a][b] * e[b]
            }
            for (a in 0 until m) rhs[i][a] += add[a]
        }
        return rhs
    }

    /**
     * Решение системы G * U = rhs блочной прогонкой.
     */
    private fun solve(rhs: Array<Array<Real>>): Array<Array<Real>> {
        require(rhs.size == n) { "Размер правой части ${rhs.size} не совпадает с числом узлов $n" }

        // Прямая прогонка.
        val bp = Array(n) { Array(m) { 0.R } }
        bp[0] = rhs[0].copyOf()
        for (i in 1 until n) {
            val mb = matVec(mult[i], bp[i - 1])
            bp[i] = Array(m) { a -> rhs[i][a] - mb[a] }
        }

        // Обратная прогонка.
        val u = Array(n) { Array(m) { 0.R } }
        u[n - 1] = matVec(dpInv[n - 1], bp[n - 1])
        for (i in n - 2 downTo 0) {
            val yRight = yCache.get(segYId[i])
            val yu = matVec(yRight, u[i + 1])
            val rhsI = Array(m) { a -> bp[i][a] + yu[a] }
            u[i] = matVec(dpInv[i], rhsI)
        }
        return u
    }

    /**
     * Рассчитать напряжения и токи для текущей мгновенной схемы
     * и разложить результат по путям.
     *
     * @param kclU коэффициент наведённой ЭДС от контактной сети
     * (0 - при построении матрицы влияния МПС, 1 - в обычном расчёте).
     */
    fun solveAndAssign(kclU: Real) {
        val u = solve(buildRhs(kclU))
        for (a in 0 until m) {
            val tr = tracks[a]
            for (i in 0 until n) tr.U[i] = u[i][a]
        }
        evalCurrents(u, kclU)
    }

    /**
     * Токи в линиях и токи в землю.
     *
     * Ток сегмента: I = Y * (U_i - U_{i+1} + E * dX).
     * Ток узла - полусумма токов соседних сегментов (как в старой реализации).
     */
    private fun evalCurrents(u: Array<Array<Real>>, kclU: Real) {
        val segI = Array(n - 1) { s ->
            val y = yCache.get(segYId[s])
            val e = Array(m) { a ->
                (tracks[a].clU[s] + tracks[a].clU[s + 1]) * (0.5 * dX) * kclU
            }
            val dv = Array(m) { a -> u[s][a] - u[s + 1][a] + e[a] }
            matVec(y, dv)
        }
        for (a in 0 until m) {
            val tr = tracks[a]

            tr.I[0] = 0.5 * (-u[0][a] / tr.Rv0 + segI[0][a])
            for (i in 1 until n - 1) {
                tr.I[i] = 0.5 * (segI[i - 1][a] + segI[i][a])
            }
            tr.I[n - 1] = 0.5 * (segI[n - 2][a] + u[n - 1][a] / tr.Rvn)

            // Накопительный ток в землю, как в старой evalIgndTrack:
            // на левой границе учитывается 1/Rv0, на правой - вычитается 1/Rvn.
            tr.Ignd[0] = u[0][a] * dShunt[0][a]
            for (i in 1 until n) {
                tr.Ignd[i] = tr.Ignd[i - 1] + u[i][a] * dShunt[i][a]
            }
            tr.Ignd[n - 1] -= u[n - 1][a] / tr.Rvn
        }
        lastSegI = segI
    }

    /**
     * Токи сегментов после последнего расчёта. Возвращает массив длины n-1:
     * ток в середине каждого отрезка между соседними узлами.
     */
    fun segmentCurrents(line: Int): Array<Real> =
        Array(lastSegI.size) { lastSegI[it][line] }

    /** Краткая информация о кэше матриц (для диагностики). */
    fun cacheInfo(): String =
        "сетка [${mesh.startX}, ${mesh.endX}], линий $m, узлов $n: " +
            "уникальных Z ${zCache.size}, уникальных Y ${yCache.size}"
}
