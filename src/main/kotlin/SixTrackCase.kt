import ots.calc.*
import ots.calc.Mesh
import ots.calc.Track
import ots.complex.*

/**
 * 6-путевой вариант 25 кВ по модели
 * `Отраб ОТС ПеремТок числен 6путн сетки _4.mph`.
 *
 * Три расчётные сетки:
 *  - 138...180 км — пути 0, 1, 2;
 *  - 152.5...159.5 км — путь 3;
 *  - 170.5...184.5 км — пути 4, 5.
 *
 * В модели `_4` есть взаимные связи 0.04+0.3i между путями 0-1, 0-2, 1-2
 * и 4-5; пути 0-2 и 4-5 дополнительно связаны МПС и точечными соединениями.
 */
fun buildSixTrackCase(useCoupledSolver: Boolean = true): Compute {
    val mesh0 = Mesh(138.0, 180.0, 0.1)
    val mesh1 = Mesh(152.5, 159.5, 0.1)
    val mesh2 = Mesh(170.5, 184.5, 0.1)

    val r = arrayOf(PV(0.0, 0.12615.R + 0.5871.I))
    val rp20 = arrayOf(PV(0.0, 20.0.R))
    val rp11 = arrayOf(PV(0.0, 1.1.R))
    val rp10 = arrayOf(PV(0.0, 10.0.R))
    val empty = arrayOf<PV>()

    val fot0 = arrayOf(
        PV(140.5, 2300.R),
        PV(160.2, 2400.R),
        PV(176.7, 3000.R)
    )
    val eps0 = arrayOf(PV(149.0, 800.R), PV(171.2, 3400.R))
    val eps1 = arrayOf(PV(156.7, 1900.R))
    val eps2 = arrayOf(PV(145.3, 1600.R))
    val fot4 = arrayOf(PV(180.7, 1400.R))
    val eps5 = arrayOf(PV(182.6, 1400.R))

    val track0 = Track("T0", mesh0, r, rp20, fot0, eps0, null, null, null)
    val track1 = Track("T1", mesh0, r, rp20, empty, eps1, null, null, null)
    val track2 = Track("T2", mesh0, r, rp20, empty, eps2, null, null, null)
    val track3 = Track("T3", mesh1, r, rp11, empty, empty, 1e6.R, 1e6.R, null)
    val track4 = Track("T4", mesh2, r, rp10, fot4, empty, 1e6.R, null, null)
    val track5 = Track("T5", mesh2, r, rp10, empty, eps5, 1e6.R, null, null)

    val mps = arrayOf(
        Mps(track0, track1, 140.5, 140.5, 0.9e-3.R),
        Mps(track1, track2, 140.5, 140.5, 0.9e-3.R),
        Mps(track0, track1, 151.5, 151.5, 1.5e-3.R),
        Mps(track0, track2, 155.5, 155.5, 1.6e-3.R),
        Mps(track0, track2, 156.5, 156.5, 1e6.R),
        Mps(track0, track1, 160.2, 160.2, 1.4e-3.R),
        Mps(track1, track2, 160.2, 160.2, 1.1e-3.R),
        Mps(track1, track2, 167.2, 167.2, 1.4e-3.R),
        Mps(track0, track1, 176.7, 176.7, 0.7e-3.R),
        Mps(track1, track2, 177.1, 177.1, 1.8e-3.R),
        Mps(track4, track5, 180.7, 180.7, 1.0e-3.R),
        Mps(track4, track5, 181.7, 181.7, 1e6.R),
        Mps(track0, track3, 152.5, 152.5, 1.0e-5.R),
        Mps(track1, track4, 170.5, 170.5, 1.0e-5.R),
        Mps(track2, track5, 170.5, 170.5, 1.0e-5.R)
    )

    val zMut = 0.04.R + 0.3.I
    val relres = RelativeResist()
    // MeshRelativeResist хранит данные одной сетки: для mesh0 и mesh2
    // нужны отдельные экземпляры.
    relres.set(
        MeshRelativeResist(
            mutableMapOf(
                MRRKey(track0, track1) to arrayOf(PV(0.0, zMut)),
                MRRKey(track0, track2) to arrayOf(PV(0.0, zMut)),
                MRRKey(track1, track2) to arrayOf(PV(0.0, zMut))
            )
        )
    )
    relres.set(
        MeshRelativeResist(
            mutableMapOf(
                MRRKey(track4, track5) to arrayOf(PV(0.0, zMut))
            )
        )
    )

    return Compute(
        arrayOf(track0, track1, track2, track3, track4, track5),
        mps,
        arrayOf(mesh0, mesh1, mesh2),
        relres,
        useCoupledSolver = useCoupledSolver
    )
}
