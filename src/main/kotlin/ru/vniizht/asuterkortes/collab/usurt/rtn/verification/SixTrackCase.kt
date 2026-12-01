package ru.vniizht.asuterkortes.collab.usurt.rtn.verification

import org.apache.commons.math3.complex.Complex
import ru.vniizht.asuterkortes.collab.usurt.rtn.ac.MRRKey
import ru.vniizht.asuterkortes.collab.usurt.rtn.ac.OtsAcHeterogRailSolver
import ru.vniizht.asuterkortes.collab.usurt.rtn.ac.PV
import ru.vniizht.asuterkortes.collab.usurt.rtn.ac.RtnAcComputingSettings
import ru.vniizht.asuterkortes.collab.usurt.rtn.ac.RtnAcMps
import ru.vniizht.asuterkortes.collab.usurt.rtn.ac.RtnAcMesh
import ru.vniizht.asuterkortes.collab.usurt.rtn.ac.RtnAcMeshRelativeResist
import ru.vniizht.asuterkortes.collab.usurt.rtn.ac.RtnAcRelativeResist
import ru.vniizht.asuterkortes.collab.usurt.rtn.ac.RtnAcTrack

/**
 * 6-путевой вариант 25 кВ по модели
 * `Отраб ОТС ПеремТок числен 6путн сетки _4.mph`.
 *
 * Три расчётные сетки:
 *  - 138...180 км — пути 0, 1, 2;
 *  - 152.5...159.5 км — путь 3;
 *  - 170.5...184.5 км — пути 4, 5.
 */
object SixTrackCase {

    private fun pv(coord: Double, re: Double, im: Double = 0.0): PV =
        PV.createInstance(coord, re, im)

    fun build(): OtsAcHeterogRailSolver {
        val mesh0 = RtnAcMesh.createInstance(138.0, 180.0, 0.1)
        val mesh1 = RtnAcMesh.createInstance(152.5, 159.5, 0.1)
        val mesh2 = RtnAcMesh.createInstance(170.5, 184.5, 0.1)

        val r = Complex(0.12615, 0.5871)
        val rp20 = Complex(20.0, 0.0)
        val rp11 = Complex(1.1, 0.0)
        val rp10 = Complex(10.0, 0.0)

        fun track(
            name: String,
            number: Int,
            mesh: RtnAcMesh,
            rp: Complex,
            fot: List<PV>,
            eps: List<PV>,
            rv0: Complex?,
            rvn: Complex?
        ): RtnAcTrack = RtnAcTrack.createInstance(
            branchIndex = 0,
            trackNumber = number,
            name = name,
            mesh = mesh,
            r = arrayOf(pv(0.0, r.real, r.imaginary)),
            rp = arrayOf(pv(0.0, rp.real, rp.imaginary)),
            fot = fot.toMutableList(),
            eps = eps.toMutableList(),
            iRv0 = rv0,
            iRvn = rvn,
            iclU = null,
            zaz = arrayOf(),
            Rtch = arrayOf()
        )

        val fot0 = listOf(pv(140.5, 2300.0), pv(160.2, 2400.0), pv(176.7, 3000.0))
        val eps0 = listOf(pv(149.0, 800.0), pv(171.2, 3400.0))
        val eps1 = listOf(pv(156.7, 1900.0))
        val eps2 = listOf(pv(145.3, 1600.0))
        val fot4 = listOf(pv(180.7, 1400.0))
        val eps5 = listOf(pv(182.6, 1400.0))
        val empty = emptyList<PV>()

        val t0 = track("T0", 1, mesh0, rp20, fot0, eps0, null, null)
        val t1 = track("T1", 2, mesh0, rp20, empty, eps1, null, null)
        val t2 = track("T2", 3, mesh0, rp20, empty, eps2, null, null)
        val t3 = track("T3", 4, mesh1, rp11, empty, empty, Complex(1e6), Complex(1e6))
        val t4 = track("T4", 5, mesh2, rp10, fot4, empty, Complex(1e6), null)
        val t5 = track("T5", 6, mesh2, rp10, empty, eps5, Complex(1e6), null)

        val mps = mutableListOf(
            RtnAcMps.createInstance(t0, t1, 140.5, 140.5, 0.9e-3, 0.0),
            RtnAcMps.createInstance(t1, t2, 140.5, 140.5, 0.9e-3, 0.0),
            RtnAcMps.createInstance(t0, t1, 151.5, 151.5, 1.5e-3, 0.0),
            RtnAcMps.createInstance(t0, t2, 155.5, 155.5, 1.6e-3, 0.0),
            RtnAcMps.createInstance(t0, t2, 156.5, 156.5, 1e6, 0.0),
            RtnAcMps.createInstance(t0, t1, 160.2, 160.2, 1.4e-3, 0.0),
            RtnAcMps.createInstance(t1, t2, 160.2, 160.2, 1.1e-3, 0.0),
            RtnAcMps.createInstance(t1, t2, 167.2, 167.2, 1.4e-3, 0.0),
            RtnAcMps.createInstance(t0, t1, 176.7, 176.7, 0.7e-3, 0.0),
            RtnAcMps.createInstance(t1, t2, 177.1, 177.1, 1.8e-3, 0.0),
            RtnAcMps.createInstance(t4, t5, 180.7, 180.7, 1.0e-3, 0.0),
            RtnAcMps.createInstance(t4, t5, 181.7, 181.7, 1e6, 0.0),
            RtnAcMps.createInstance(t0, t3, 152.5, 152.5, 1.0e-5, 0.0),
            RtnAcMps.createInstance(t1, t4, 170.5, 170.5, 1.0e-5, 0.0),
            RtnAcMps.createInstance(t2, t5, 170.5, 170.5, 1.0e-5, 0.0)
        )

        val zMut = pv(0.0, 0.04, 0.3)
        val relres = RtnAcRelativeResist.createInstance()
        relres.set(
            mesh0,
            RtnAcMeshRelativeResist.createInstance(
                mutableMapOf(
                    MRRKey.createInstance(t0, t1) to arrayOf(zMut),
                    MRRKey.createInstance(t0, t2) to arrayOf(zMut),
                    MRRKey.createInstance(t1, t2) to arrayOf(zMut)
                )
            )
        )
        relres.set(
            mesh2,
            RtnAcMeshRelativeResist.createInstance(
                mutableMapOf(
                    MRRKey.createInstance(t4, t5) to arrayOf(zMut)
                )
            )
        )

        val settings = RtnAcComputingSettings(isDirectSolver = true)
        return OtsAcHeterogRailSolver.createInstance(
            arrayOf(t0, t1, t2, t3, t4, t5),
            mps.toTypedArray(),
            arrayOf(mesh0, mesh1, mesh2),
            relres,
            settings
        )
    }
}
