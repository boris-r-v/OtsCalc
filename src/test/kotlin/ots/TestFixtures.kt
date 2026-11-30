package ots

import ots.calc.Compute
import ots.calc.MRRKey
import ots.calc.Mesh
import ots.calc.MeshRelativeResist
import ots.calc.Mps
import ots.calc.PV
import ots.calc.RelativeResist
import ots.calc.Real
import ots.calc.Track
import ots.complex.R
import ots.complex.complex
import java.io.OutputStream
import java.io.PrintStream

/**
 * Общие построители тестовых схем.
 *
 * Все схемы маленькие (5...11 узлов), чтобы модульные проверки оставались
 * быстрыми. Расчёт ядра печатает диагностику в stdout, поэтому построение
 * и расчёт выполняются внутри [quiet].
 */

/** Выполняет блок, подавляя вывод расчётного ядра. */
internal fun <T> quiet(block: () -> T): T {
    val realOut = System.out
    val sink = PrintStream(OutputStream.nullOutputStream())
    System.setOut(sink)
    try {
        return block()
    } finally {
        System.setOut(realOut)
        sink.close()
    }
}

/** Однородное погонное сопротивление рельсов, Ом/км. */
internal fun uniformR(value: Real = complex(0.1, 0.5)): Array<PV> = arrayOf(PV(0.0, value))

/** Однородное переходное сопротивление рельс-земля, Ом*км. */
internal fun uniformRp(value: Real = 10.0.R): Array<PV> = arrayOf(PV(0.0, value))

/** Создаёт путь; параметры по умолчанию соответствуют однородной линии. */
internal fun makeTrack(
    name: String,
    mesh: Mesh,
    fot: Array<PV> = emptyArray(),
    eps: Array<PV> = emptyArray(),
    r: Array<PV> = uniformR(),
    rp: Array<PV> = uniformRp(),
    iRv0: Real? = null,
    iRvn: Real? = null,
    iclU: Array<PV>? = null,
    zaz: Array<PV> = emptyArray(),
    Rtch: Array<PV> = emptyArray()
): Track = Track(name, mesh, r, rp, fot, eps, iRv0, iRvn, iclU, zaz, Rtch)

/**
 * Один путь с одним ФОТ и одним ЭПС.
 * По умолчанию сетка 0...2 км с шагом 0.5 км (5 узлов).
 */
internal fun oneTrackCompute(
    mesh: Mesh = Mesh(0.0, 2.0, 0.5),
    fotX: Double = 0.0,
    epsX: Double = 1.0,
    current: Real = 100.0.R,
    r: Array<PV> = uniformR(),
    rp: Array<PV> = uniformRp()
): Compute {
    val track = makeTrack(
        "T",
        mesh,
        fot = arrayOf(PV(fotX, current)),
        eps = arrayOf(PV(epsX, current)),
        r = r,
        rp = rp
    )
    return quiet { Compute(arrayOf(track), emptyArray(), arrayOf(mesh), RelativeResist()) }
}

/**
 * Два пути на одной сетке. Первый путь содержит ФОТ и ЭПС, второй - только
 * пассивную линию. По желанию задаётся взаимное сопротивление и МПС.
 */
internal fun twoTrackCompute(
    useCoupledSolver: Boolean = true,
    mutual: Real? = null,
    withMps: Boolean = false,
    mpsR: Real = 0.01.R
): Compute {
    val mesh = Mesh(0.0, 2.0, 0.5)
    val t1 = makeTrack(
        "T1",
        mesh,
        fot = arrayOf(PV(0.0, 100.0.R)),
        eps = arrayOf(PV(1.0, 100.0.R))
    )
    val t2 = makeTrack("T2", mesh)
    val relres = RelativeResist()
    if (mutual != null) {
        relres.set(
            MeshRelativeResist(
                mutableMapOf(MRRKey(t1, t2) to arrayOf(PV(0.0, mutual)))
            )
        )
    }
    val mpss = if (withMps) arrayOf(Mps(t1, t2, 1.0, 1.0, mpsR)) else emptyArray()
    return quiet { Compute(arrayOf(t1, t2), mpss, arrayOf(mesh), relres, useCoupledSolver) }
}
