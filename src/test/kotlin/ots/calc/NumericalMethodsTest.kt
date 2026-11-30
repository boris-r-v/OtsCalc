package ots.calc

import ots.complex.Complex
import ots.complex.R
import ots.complex.complex
import ots.complex.exp as cExp
import ots.complex.sqrt as cSqrt
import ots.quiet
import ots.twoTrackCompute
import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertThrows
import org.junit.jupiter.api.Assertions.assertTrue
import org.junit.jupiter.api.DisplayName
import org.junit.jupiter.api.Test
import kotlin.math.abs
import kotlin.math.exp
import kotlin.math.sqrt

/**
 * Проверки численных методов: сеточная сходимость, устойчивость к малым
 * возмущениям и поведение на границах областей адекватности.
 *
 * Ориентиры взяты из отчёта (таблица 2.1 и конец раздела о погрешности):
 * - продольное сопротивление рельсов 1e-6...1e7 Ом/км;
 * - переходное сопротивление рельс-земля 1e-5...1e6 Ом·км;
 * - сосредоточенные сопротивления и заземлители 1e-6...1e7 Ом;
 * - токи в рельсах на переменном токе не более 2000 А;
 * - напряжения в рельсах не более 2000 В;
 * - максимальный рекомендуемый шаг сетки 0.1 км.
 *
 * Источники в тестах сетки ставятся в узлы, общие для всех шагов
 * (например, 4.8 км при шагах 0.4/0.2/0.1/0.05 км), чтобы отличие было
 * связано именно с дискретизацией, а не с попаданием нагрузки в середину
 * пролёта.
 */
@DisplayName("Численные методы: сетка и устойчивость")
class NumericalMethodsTest {

    private data class Case(val calc: Compute, val track: Track, val mesh: Mesh)

    private fun buildCase(
        dX: Double,
        start: Double = 0.0,
        end: Double = 10.0,
        r: Real = complex(0.1, 0.5),
        rp: Real = 10.0.R,
        fotX: Double = 0.0,
        epsX: Double = 4.8,
        current: Real = 100.0.R,
        zaz: Array<PV> = emptyArray(),
        rtch: Array<PV> = emptyArray()
    ): Case {
        val mesh = Mesh(start, end, dX)
        val track = Track(
            "T",
            mesh,
            arrayOf(PV(start, r)),
            arrayOf(PV(start, rp)),
            arrayOf(PV(fotX, current)),
            arrayOf(PV(epsX, current)),
            null,
            null,
            null,
            zaz,
            rtch
        )
        val calc = quiet { Compute(arrayOf(track), emptyArray(), arrayOf(mesh), RelativeResist()) }
        assertTrue(quiet { calc.calcOts() }, "Расчёт не сошёлся при dX=$dX")
        return Case(calc, track, mesh)
    }

    private data class CoupledCase(
        val calc: Compute,
        val tracks: Array<Track>,
        val mesh: Mesh
    )

    /**
     * Две одинаковые линии на одной сетке с взаимным сопротивлением [mutual].
     * [termination] задаёт Rv0/Rvn каждой линии; null - автосопротивление
     * sqrt(self*rp).
     */
    private fun buildCoupledCase(
        dX: Double,
        self: Double = 0.1,
        mutual: Double,
        rp: Double = 10.0,
        termination: Double? = null,
        sourceBoth: Boolean = true,
        current: Double = 100.0,
        length: Double = 10.0,
        x0: Double = 5.0
    ): CoupledCase {
        val mesh = Mesh(0.0, length, dX)
        val rv = termination?.R
        fun makeTrack(name: String, withSource: Boolean): Track = Track(
            name,
            mesh,
            arrayOf(PV(0.0, self.R)),
            arrayOf(PV(0.0, rp.R)),
            if (withSource) arrayOf(PV(x0, current.R)) else emptyArray(),
            emptyArray(),
            rv,
            rv
        )
        val t1 = makeTrack("T1", true)
        val t2 = makeTrack("T2", sourceBoth)
        val relres = RelativeResist()
        relres.set(
            MeshRelativeResist(
                mutableMapOf(MRRKey(t1, t2) to arrayOf(PV(0.0, mutual.R)))
            )
        )
        val calc = quiet { Compute(arrayOf(t1, t2), emptyArray(), arrayOf(mesh), relres) }
        return CoupledCase(calc, arrayOf(t1, t2), mesh)
    }

    private fun relativeCoupledUDiff(
        coarse: CoupledCase,
        fine: CoupledCase,
        track: Int,
        ratio: Int
    ): Double {
        var maxDiff = 0.0
        var maxRef = 0.0
        for (i in coarse.tracks[track].U.indices) {
            val a = coarse.tracks[track].U[i]
            val b = fine.tracks[track].U[i * ratio]
            maxDiff = maxOf(maxDiff, (a - b).mod)
            maxRef = maxOf(maxRef, b.mod)
        }
        return maxDiff / maxOf(maxRef, 1e-12)
    }

    /** Решение СЛАУ 4x4 над комплексными числами (для аналитического эталона). */
    private fun solve4(a0: Array<Array<Complex>>, b0: Array<Complex>): Array<Complex> {
        val n = b0.size
        val a = Array(n) { i -> a0[i].copyOf() }
        val b = b0.copyOf()
        for (col in 0 until n) {
            var pivot = col
            for (row in col + 1 until n) {
                if (a[row][col].mod > a[pivot][col].mod) pivot = row
            }
            require(a[pivot][col].mod > 1e-14) { "Аналитическая матрица вырождена" }
            if (pivot != col) {
                val t = a[col]; a[col] = a[pivot]; a[pivot] = t
                val tb = b[col]; b[col] = b[pivot]; b[pivot] = tb
            }
            val p = a[col][col]
            for (j in col until n) a[col][j] = a[col][j] / p
            b[col] = b[col] / p
            for (row in 0 until n) {
                if (row == col) continue
                val f = a[row][col]
                if (f.mod == 0.0) continue
                for (j in col until n) a[row][j] = a[row][j] - a[col][j] * f
                b[row] = b[row] - b[col] * f
            }
        }
        return b
    }

    /**
     * Точное решение конечной однородной линии с точечным источником тока
     * и резистивными заделками R на концах.
     *
     * Решается U'' = z*g*U с условиями I(0)+U(0)/R=0,
     * I(L)-U(L)/R=0 и скачком тока I(x0+)-I(x0-)=source.
     */
    private fun finiteLineU(
        zEff: Double,
        g: Double,
        termination: Double,
        length: Double,
        x0: Double,
        source: Double,
        x: Double
    ): Complex {
        val zv = cSqrt(complex(zEff / g, 0.0))
        val gamma = cSqrt(complex(zEff * g, 0.0))
        val invZv = complex(1.0, 0.0) / zv
        val invR = complex(1.0 / termination, 0.0)
        val emL = cExp(-gamma * length)
        val epL = cExp(gamma * length)
        val emX = cExp(-gamma * x0)
        val epX = cExp(gamma * x0)

        val a = arrayOf(
            arrayOf(invZv + invR, -invZv + invR, 0.0.R, 0.0.R),
            arrayOf(0.0.R, 0.0.R, emL * (invZv - invR), epL * (-invZv - invR)),
            arrayOf(emX, epX, -emX, -epX),
            arrayOf(-emX, epX, emX, -epX)
        )
        val b = arrayOf(0.0.R, 0.0.R, 0.0.R, zv * source)
        val sol = solve4(a, b)
        return if (x <= x0) {
            sol[0] * cExp(-gamma * x) + sol[1] * cExp(gamma * x)
        } else {
            sol[2] * cExp(-gamma * x) + sol[3] * cExp(gamma * x)
        }
    }

    private fun uAt(case: Case, x: Double): Complex =
        case.track.U[case.mesh.findNearIndexOverMesh(x)]

    /** Максимальное относительное отличие U на общих узлах. */
    private fun relativeUDiff(coarse: Case, fine: Case, coarseStep: Double): Double {
        var maxDiff = 0.0
        var maxRef = 0.0
        val count = (10.0 / coarseStep).toInt()
        for (k in 0..count) {
            val x = k * coarseStep
            val a = uAt(coarse, x)
            val b = uAt(fine, x)
            maxDiff = maxOf(maxDiff, (a - b).mod)
            maxRef = maxOf(maxRef, b.mod)
        }
        return maxDiff / maxOf(maxRef, 1e-12)
    }

    /** Средний ток сегмента coarse-сетки по сегментам fine-сетки. */
    private fun segmentAverages(case: Case, coarseStep: Double): DoubleArray {
        val seg = case.calc.segmentCurrents(case.track)
        val ratio = (coarseStep / case.mesh.dX).toInt()
        val count = (10.0 / coarseStep).toInt()
        return DoubleArray(count) { i ->
            var sum = 0.0
            for (j in 0 until ratio) sum += seg[i * ratio + j].mod
            sum / ratio
        }
    }

    /** Максимальное относительное отличие средних токов сегментов. */
    private fun relativeSegmentDiff(coarse: Case, fine: Case, coarseStep: Double): Double {
        val a = segmentAverages(coarse, coarseStep)
        val b = segmentAverages(fine, coarseStep)
        var maxDiff = 0.0
        var maxRef = 0.0
        for (i in a.indices) {
            maxDiff = maxOf(maxDiff, abs(a[i] - b[i]))
            maxRef = maxOf(maxRef, b[i])
        }
        return maxDiff / maxOf(maxRef, 1e-12)
    }

    private fun maxU(case: Case): Double = case.track.U.maxOf { it.mod }
    private fun maxI(case: Case): Double = case.track.I.maxOf { it.mod }

    @Test
    fun `шаг 0_1 км даёт погрешность лучше 0_1 процента`() {
        val c10 = buildCase(0.1)
        val c05 = buildCase(0.05)
        val u = relativeUDiff(c10, c05, 0.1)
        val i = relativeSegmentDiff(c10, c05, 0.1)
        assertTrue(u < 1e-3, "U: относительное отличие $u")
        assertTrue(i < 1e-4, "I сегментов: относительное отличие $i")
    }

    @Test
    fun `погрешность убывает при измельчении сетки`() {
        val c40 = buildCase(0.4)
        val c20 = buildCase(0.2)
        val c10 = buildCase(0.1)
        val c05 = buildCase(0.05)

        val u1 = relativeUDiff(c40, c20, 0.4)
        val u2 = relativeUDiff(c20, c10, 0.2)
        val u3 = relativeUDiff(c10, c05, 0.1)
        assertTrue(u2 < u1, "U: $u2 должно быть меньше $u1")
        assertTrue(u3 < u2, "U: $u3 должно быть меньше $u2")

        val i1 = relativeSegmentDiff(c40, c20, 0.4)
        val i2 = relativeSegmentDiff(c20, c10, 0.2)
        val i3 = relativeSegmentDiff(c10, c05, 0.1)
        assertTrue(i2 < i1, "I: $i2 должно быть меньше $i1")
        assertTrue(i3 < i2, "I: $i3 должно быть меньше $i2")
    }

    @Test
    fun `связанные линии сходятся по сетке`() {
        fun buildCoupled(dX: Double): Compute {
            val mesh = Mesh(0.0, 4.0, dX)
            val r = arrayOf(PV(0.0, complex(0.1, 0.5)))
            val rp = arrayOf(PV(0.0, 10.0.R))
            val t1 = Track(
                "T1", mesh, r, rp,
                arrayOf(PV(0.0, 100.0.R)),
                arrayOf(PV(2.4, 100.0.R))
            )
            val t2 = Track("T2", mesh, r, rp, emptyArray(), emptyArray())
            val relres = RelativeResist()
            relres.set(
                MeshRelativeResist(
                    mutableMapOf(MRRKey(t1, t2) to arrayOf(PV(0.0, complex(0.05, 0.3))))
                )
            )
            val calc = quiet { Compute(arrayOf(t1, t2), emptyArray(), arrayOf(mesh), relres) }
            assertTrue(quiet { calc.calcOts() }, "Связанный расчёт не сошёлся при dX=$dX")
            return calc
        }

        val coarse = buildCoupled(0.1)
        val fine = buildCoupled(0.05)
        val ratio = 2
        for (track in coarse.tracks.indices) {
            var maxDiff = 0.0
            var maxRef = 0.0
            for (i in coarse.tracks[track].U.indices) {
                val a = coarse.tracks[track].U[i]
                val b = fine.tracks[track].U[i * ratio]
                maxDiff = maxOf(maxDiff, (a - b).mod)
                maxRef = maxOf(maxRef, b.mod)
            }
            val rel = maxDiff / maxOf(maxRef, 1e-12)
            assertTrue(rel < 1e-3, "U пути $track: относительное отличие $rel")
        }
    }

    @Test
    fun `малое изменение тока вызывает малое изменение напряжения`() {
        val base = buildCase(0.1)
        val perturbed = buildCase(
            0.1,
            current = complex(100.0 * (1.0 + 1e-6), 0.0)
        )
        val rel = relativeUDiff(base, perturbed, 0.1)
        assertTrue(rel > 0.0, "Возмущение не повлияло на решение")
        assertTrue(rel < 1e-5, "Относительное изменение U: $rel")
    }

    @Test
    fun `малое изменение параметров линии вызывает малое изменение напряжения`() {
        val base = buildCase(0.1)
        val rPerturbed = buildCase(
            0.1,
            r = complex(0.1 * (1.0 + 1e-6), 0.5 * (1.0 + 1e-6))
        )
        val rpPerturbed = buildCase(0.1, rp = 10.0.R * (1.0 + 1e-6))

        val relR = relativeUDiff(base, rPerturbed, 0.1)
        val relRp = relativeUDiff(base, rpPerturbed, 0.1)
        assertTrue(relR < 1e-5, "Относительное изменение U при возмущении r: $relR")
        assertTrue(relRp < 1e-5, "Относительное изменение U при возмущении rp: $relRp")
    }

    @Test
    fun `допустимые диапазоны r и rp дают конечный результат`() {
        for (r in listOf(1e-6, 1e7)) {
            for (rp in listOf(1e-5, 1e6)) {
                val case = buildCase(
                    0.1,
                    r = complex(r, r),
                    rp = complex(rp, 0.0),
                    current = 2000.0.R
                )
                assertTrue(
                    case.track.U.all { it.mod.isFinite() },
                    "U не конечно при r=$r, rp=$rp"
                )
                assertTrue(
                    case.track.I.all { it.mod.isFinite() },
                    "I не конечен при r=$r, rp=$rp"
                )
            }
        }
    }

    @Test
    fun `нормальный режим укладывается в допустимые токи и напряжения`() {
        val case = buildCase(0.1, current = 2000.0.R)
        assertTrue(maxI(case) <= 2000.0, "maxI=${maxI(case)} А")
        assertTrue(maxU(case) <= 2000.0, "maxU=${maxU(case)} В")
    }

    @Test
    fun `крайние сосредоточенные сопротивления не дают NaN`() {
        for (value in listOf(1e-6, 1e7)) {
            val withZaz = buildCase(
                0.1,
                zaz = arrayOf(PV(5.0, complex(value, 0.0)))
            )
            assertTrue(
                withZaz.track.U.all { it.mod.isFinite() },
                "U не конечно при ЗАЗ=$value"
            )
            assertTrue(
                withZaz.track.I.all { it.mod.isFinite() },
                "I не конечен при ЗАЗ=$value"
            )

            val withRtch = buildCase(
                0.1,
                rtch = arrayOf(PV(5.0, complex(value, 0.0)))
            )
            assertTrue(
                withRtch.track.U.all { it.mod.isFinite() },
                "U не конечно при Rtch=$value"
            )
            assertTrue(
                withRtch.track.I.all { it.mod.isFinite() },
                "I не конечен при Rtch=$value"
            )
        }
    }

    @Test
    fun `МПС на границах диапазона сопротивлений считается`() {
        for (value in listOf(1e-6, 1e7)) {
            val calc = twoTrackCompute(
                withMps = true,
                mpsR = complex(value, 0.0)
            )
            assertTrue(quiet { calc.calcOts() }, "Расчёт с МПС=$value не сошёлся")
            assertTrue(
                calc.tracks.all { track -> track.U.all { it.mod.isFinite() } },
                "U не конечно при МПС=$value"
            )
            assertTrue(
                calc.tracks.all { track -> track.I.all { it.mod.isFinite() } },
                "I не конечен при МПС=$value"
            )
        }
    }

    @Test
    fun `однородная линия с согласованными концами совпадает с аналитикой`() {
        val dX = 0.05
        val mesh = Mesh(0.0, 10.0, dX)
        val track = Track(
            "T",
            mesh,
            arrayOf(PV(0.0, 0.1.R)),
            arrayOf(PV(0.0, 10.0.R)),
            arrayOf(PV(5.0, 100.0.R)),
            emptyArray()
        )
        val calc = quiet { Compute(arrayOf(track), emptyArray(), arrayOf(mesh), RelativeResist()) }
        assertTrue(quiet { calc.calcOts() })

        // Zв = sqrt(r*rp) = 1 Ом, gamma = sqrt(r/rp) = 0.1 1/км.
        // Источник 100 А в точке 5 км, концы согласованы (Rv0=Rvn=Zв).
        // Аналитическое решение: U(x) = -(I*Zв/2)*exp(-gamma*|x-5|).
        val zv = 1.0
        val gamma = 0.1
        for (x in listOf(0.0, 1.0, 2.5, 5.0, 7.5, 9.0, 10.0)) {
            val expected = -100.0 * zv / 2.0 * kotlin.math.exp(-gamma * abs(x - 5.0))
            val actual = track.U[mesh.findNearIndexOverMesh(x)].re
            assertEquals(expected, actual, 0.01, "U($x)")
        }
    }

    @Test
    fun `общая мода двух связанных линий совпадает с аналитикой`() {
        val self = 0.1
        val rp = 10.0
        for (mutual in listOf(0.05, 0.2)) {
            // Возбуждаем только общую моду: одинаковые источники на обоих
            // путях и согласование на волновое сопротивление общей моды.
            val r = sqrt((self + mutual) * rp)
            val case = buildCoupledCase(
                dX = 0.05,
                self = self,
                mutual = mutual,
                rp = rp,
                termination = r,
                sourceBoth = true
            )
            assertTrue(quiet { case.calc.calcOts() }, "mutual=$mutual")

            val zv = sqrt((self + mutual) * rp)
            val gamma = sqrt((self + mutual) / rp)
            for (x in listOf(0.0, 2.5, 5.0, 7.5, 10.0)) {
                val expected = -100.0 * zv / 2.0 * exp(-gamma * abs(x - 5.0))
                val i = case.mesh.findNearIndexOverMesh(x)
                assertEquals(expected, case.tracks[0].U[i].re, 0.01, "U1($x), mutual=$mutual")
                assertEquals(expected, case.tracks[1].U[i].re, 0.01, "U2($x), mutual=$mutual")
                assertEquals(
                    0.0,
                    (case.tracks[0].U[i] - case.tracks[1].U[i]).mod,
                    1e-9,
                    "симметрия U($x), mutual=$mutual"
                )
            }
        }
    }

    @Test
    fun `асимметричный источник при взаимном сопротивлении больше собственного совпадает с аналитикой`() {
        val self = 0.1
        val rp = 10.0
        val g = 1.0 / rp
        val length = 10.0
        val x0 = 5.0
        val current = 100.0
        for (mutual in listOf(0.2, 0.5)) {
            val case = buildCoupledCase(
                dX = 0.05,
                self = self,
                mutual = mutual,
                rp = rp,
                sourceBoth = false,
                current = current
            )
            assertTrue(quiet { case.calc.calcOts() }, "mutual=$mutual")

            val r = sqrt(self * rp)
            val j = -current / 2.0 // источник только на первом пути
            for (x in listOf(0.0, 2.5, 5.0, 7.5, 10.0)) {
                val uPlus = finiteLineU(self + mutual, g, r, length, x0, j, x)
                val uMinus = finiteLineU(self - mutual, g, r, length, x0, j, x)
                val expected1 = uPlus + uMinus
                val expected2 = uPlus - uMinus
                val i = case.mesh.findNearIndexOverMesh(x)
                assertEquals(
                    expected1.re,
                    case.tracks[0].U[i].re,
                    0.01,
                    "U1($x), mutual=$mutual"
                )
                assertEquals(
                    expected2.re,
                    case.tracks[1].U[i].re,
                    0.01,
                    "U2($x), mutual=$mutual"
                )
            }
        }
    }

    @Test
    fun `асимметричный источник при взаимном сопротивлении больше собственного устойчив`() {
        for (mutual in listOf(0.2, 0.5)) {
            val coarse = buildCoupledCase(
                dX = 0.1, mutual = mutual, sourceBoth = false
            )
            val fine = buildCoupledCase(
                dX = 0.05, mutual = mutual, sourceBoth = false
            )
            assertTrue(quiet { coarse.calc.calcOts() }, "mutual=$mutual, dX=0.1")
            assertTrue(quiet { fine.calc.calcOts() }, "mutual=$mutual, dX=0.05")

            for (track in 0..1) {
                assertTrue(
                    fine.tracks[track].U.all { it.mod.isFinite() },
                    "U пути $track не конечно при mutual=$mutual"
                )
                assertTrue(
                    fine.tracks[track].I.all { it.mod.isFinite() },
                    "I пути $track не конечен при mutual=$mutual"
                )
                val rel = relativeCoupledUDiff(coarse, fine, track, ratio = 2)
                assertTrue(
                    rel < 1e-3,
                    "mutual=$mutual, путь $track: относительное отличие U $rel"
                )
            }
            assertTrue(
                fine.tracks[1].U.any { it.mod > 1e-6 },
                "второй путь не возбуждён при mutual=$mutual"
            )
        }
    }

    @Test
    fun `взаимное сопротивление больше собственного сохраняет линейность`() {
        val base = buildCoupledCase(
            dX = 0.1, mutual = 0.5, sourceBoth = false, current = 100.0
        )
        val perturbed = buildCoupledCase(
            dX = 0.1, mutual = 0.5, sourceBoth = false, current = 100.0 * (1.0 + 1e-6)
        )
        assertTrue(quiet { base.calc.calcOts() })
        assertTrue(quiet { perturbed.calc.calcOts() })

        for (track in 0..1) {
            val rel = relativeCoupledUDiff(base, perturbed, track, ratio = 1)
            assertTrue(rel < 1e-5, "путь $track: относительное изменение U $rel")
        }
    }

    @Test
    fun `при взаимном сопротивлении, равном собственному, матрица вырождена`() {
        val case = buildCoupledCase(
            dX = 0.1, mutual = 0.1, sourceBoth = false
        )
        assertThrows(IllegalStateException::class.java) {
            quiet { case.calc.calcOts() }
        }
    }

    @Test
    fun `повторный расчёт даёт тот же результат`() {
        val case = buildCase(0.1)
        val u = case.track.U.copyOf()
        val i = case.track.I.copyOf()
        assertTrue(quiet { case.calc.calcOts() })
        for (k in u.indices) {
            assertEquals(0.0, (u[k] - case.track.U[k]).mod, 0.0, "U[$k]")
            assertEquals(0.0, (i[k] - case.track.I[k]).mod, 0.0, "I[$k]")
        }
    }
}
