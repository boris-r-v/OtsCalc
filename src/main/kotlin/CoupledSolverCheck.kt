import ots.calc.*
import ots.calc.Track as OtsTrack
import ots.complex.*

/**
 * Диагностическое сравнение нового блочного решателя со старым
 * итерационным алгоритмом при нулевых взаимных сопротивлениях.
 *
 * ВАЖНО: старый решатель некорректен и не является эталоном. Совпадение
 * в вырожденном случае ничего не доказывает о корректности; для проверки
 * нового решателя используйте JUnit-инварианты и COMSOL-верификацию.
 *
 * Запуск:
 *   gradlew runMain -PmainClass=CoupledSolverCheckKt
 */
private data class CaseResult(val u: Array<Real>, val i: Array<Real>)

private fun runCase(useCoupled: Boolean, lines: Int): List<CaseResult> {
    val mesh = Mesh(0.0, 10.0, 0.1)
    val tracks = mutableListOf<OtsTrack>()
    for (n in 0 until lines) {
        val r = arrayOf(PV(0.0, complex(0.1 + 0.01 * n, 0.5 + 0.05 * n)))
        val rp = arrayOf(PV(0.0, complex(10.0 + n, 0.0)))
        val fot = if (n == 0) arrayOf(PV(5.0, 100.R)) else emptyArray()
        val eps = arrayOf(PV(6.0 + n, 50.R + 10.R * n))
        tracks.add(OtsTrack("T$n", mesh, r, rp, fot, eps, null, null, arrayOf(PV(0.0, 0.R))))
    }
    val mps = if (lines > 1) {
        arrayOf(Mps(tracks[0], tracks[1], 5.0, 5.0, 0.001.R))
    } else emptyArray()
    val calc = Compute(
        tracks.toTypedArray(), mps, arrayOf(mesh), RelativeResist(),
        useCoupledSolver = useCoupled
    )
    calc.calcOts()
    return tracks.map { CaseResult(it.U.copyOf(), it.I.copyOf()) }
}

private fun compare(label: String, a: List<CaseResult>, b: List<CaseResult>) {
    var maxU = 0.0
    var maxI = 0.0
    for (k in a.indices) {
        for (j in a[k].u.indices) {
            maxU = maxOf(maxU, (a[k].u[j] - b[k].u[j]).mod)
            maxI = maxOf(maxI, (a[k].i[j] - b[k].i[j]).mod)
        }
    }
    println("$label: max |dU| = $maxU, max |dI| = $maxI")
}

fun main() {
    println("ДИАГНОСТИКА: старый решатель не является эталоном корректности.")
    for (lines in listOf(1, 2)) {
        val new = runCase(true, lines)
        val old = runCase(false, lines)
        compare("линий $lines, взаимные сопротивления = 0", new, old)
    }
    println("Диагностика завершена.")
}
