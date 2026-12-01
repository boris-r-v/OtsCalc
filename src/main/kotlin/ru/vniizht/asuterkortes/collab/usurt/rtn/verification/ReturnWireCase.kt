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
 * Двухпутный участок 25 кВ с обратными проводами (ОП) и без них.
 *
 * Исходные данные соответствуют модели COMSOL
 * `Отраб ОТС ПеремТок 2путн с ОП.mph`.
 */
object ReturnWireCase {

    private fun pv(coord: Double, re: Double, im: Double = 0.0): PV =
        PV.createInstance(coord, re, im)

    fun build(withReturnWire: Boolean, mutualScale: Double = 1.0): OtsAcHeterogRailSolver {
        val mesh = RtnAcMesh.createInstance(8.0, 52.0, 0.1)
        val u0 = arrayOf(pv(0.0, 0.0))

        fun track(
            name: String,
            number: Int,
            r: Complex,
            rp: Complex,
            fot: List<PV>,
            eps: List<PV>
        ): RtnAcTrack = RtnAcTrack.createInstance(
            branchIndex = 0,
            trackNumber = number,
            name = name,
            mesh = mesh,
            r = arrayOf(pv(8.0, r.real, r.imaginary)),
            rp = arrayOf(pv(8.0, rp.real, rp.imaginary)),
            fot = fot.toMutableList(),
            eps = eps.toMutableList(),
            iRv0 = null,
            iRvn = null,
            iclU = u0,
            zaz = arrayOf(),
            Rtch = arrayOf()
        )

        val rRR = Complex(0.12615, 0.5871)
        val rOP = Complex(0.1276, 0.7150)
        val rpRR = Complex(20.0, 0.0)
        val rpOP = Complex(5.0, 0.0)

        val fot0 = listOf(pv(10.0, 700.0), pv(50.0, 500.0))
        val eps0 = listOf(pv(15.0, 400.0), pv(48.0, 300.0))
        val eps1 = listOf(pv(12.0, 300.0), pv(42.0, 350.0))
        val empty = emptyList<PV>()

        val rr1 = track("RR1", 1, rRR, rpRR, fot0, eps0)
        val rr2 = track("RR2", 2, rRR, rpRR, empty, eps1)
        val tracks = mutableListOf(rr1, rr2)

        val mps = mutableListOf(
            RtnAcMps.createInstance(rr1, rr2, 10.0, 10.0, 0.9e-3, 0.0),
            RtnAcMps.createInstance(rr1, rr2, 30.0, 30.0, 0.9e-3, 0.0),
            RtnAcMps.createInstance(rr1, rr2, 50.0, 50.0, 0.9e-3, 0.0)
        )

        val relMap = mutableMapOf<MRRKey, Array<PV>>()
        fun putRel(a: RtnAcTrack, b: RtnAcTrack, re: Double, im: Double) {
            val value = arrayOf(pv(8.0, re * mutualScale, im * mutualScale))
            // Ключ MRRKey коммутативен; дублируем обе ориентации,
            // как это делает MeshRelativeResist в основной системе.
            relMap[MRRKey.createInstance(a, b)] = value
            relMap[MRRKey.createInstance(b, a)] = value
        }

        putRel(rr1, rr2, 0.0493, 0.3066)

        if (withReturnWire) {
            val op1 = track("OP1", 3, rOP, rpOP, empty, empty)
            val op2 = track("OP2", 4, rOP, rpOP, empty, empty)
            tracks += op1
            tracks += op2

            var x = 10.0
            while (x <= 50.0) {
                mps += RtnAcMps.createInstance(rr1, op1, x, x, 1.5e-3, 0.0)
                mps += RtnAcMps.createInstance(rr2, op2, x, x, 1.5e-3, 0.0)
                x += 5.0
            }

            putRel(op1, op2, 0.0493, 0.2466)
            putRel(op1, rr1, 0.0493, 0.2918)
            putRel(op2, rr2, 0.0493, 0.2918)
            putRel(op1, rr2, 0.0493, 0.2615)
            putRel(op2, rr1, 0.0493, 0.2615)
        }

        val relres = RtnAcRelativeResist.createInstance()
        relres.set(mesh, RtnAcMeshRelativeResist.createInstance(relMap))

        val settings = RtnAcComputingSettings(isDirectSolver = true)
        return OtsAcHeterogRailSolver.createInstance(
            tracks.toTypedArray(), mps.toTypedArray(), arrayOf(mesh), relres, settings
        )
    }
}
