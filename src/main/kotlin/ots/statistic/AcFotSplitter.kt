package ots.statistic

import ots.calc.Compute
import ots.calc.PV
import ots.calc.Track
import ots.complex.R

/**
 * Распределяет токи ЭПС между соседними ФОТ на переменном токе.
 *
 * Для каждого поезда на сетке находятся два соседних ФОТ, между которыми
 * он находится. Ток поезда делится обратно пропорционально расстоянию
 * до этих ФОТ:
 *
 *     I_лев  = I * (x_прав - x) / (x_прав - x_лев)
 *     I_прав = I * (x - x_лев) / (x_прав - x_лев)
 *
 * Если поезд находится левее первого или правее последнего ФОТ, весь его
 * ток относится к ближайшему крайнему ФОТ. Если на сетке задан один ФОТ,
 * весь ток также относится к нему.
 *
 * Токи всех поездов на одной сетке суммируются по ФОТ. Результат
 * записывается в [Track.fot], поэтому [update] нужно вызывать перед
 * каждым расчётом мгновенной схемы, когда поезда уже сдвинуты.
 *
 * Класс предназначен для имитации движения ЭПС и не используется
 * непосредственно в расчётном ядре.
 */
class AcFotSplitter(private val cmp: Compute) {

    private data class FotSlot(val track: Track, val index: Int, val pv: PV)

    /**
     * Пересчитывает токи всех ФОТ по текущим положениям и токам ЭПС.
     */
    fun update() {
        cmp.tracks.groupBy { it.mesh }.forEach { (_, tracks) ->
            val fotSlots = tracks.flatMap { tr ->
                tr.fot.mapIndexed { index, pv -> FotSlot(tr, index, pv) }
            }
            if (fotSlots.isEmpty()) return@forEach

            // Токи ФОТ полностью определяются токами ЭПС на этой сетке.
            fotSlots.forEach { it.pv.value = 0.R }
            val sorted = fotSlots.sortedBy { it.pv.point }
            val trains = tracks.flatMap { it.eps.toList() }
            trains.forEach { distribute(it, sorted) }
        }
    }

    private fun distribute(train: PV, fots: List<FotSlot>) {
        if (fots.size == 1) {
            fots[0].pv.value += train.value
            return
        }

        val x = train.point
        val leftEdge = fots.first().pv.point
        val rightEdge = fots.last().pv.point

        if (x <= leftEdge) {
            fots.first().pv.value += train.value
            return
        }
        if (x >= rightEdge) {
            fots.last().pv.value += train.value
            return
        }

        // Ищем пару соседних ФОТ, между которыми находится поезд.
        var i = 0
        while (i < fots.size - 2 && x >= fots[i + 1].pv.point) i++
        val left = fots[i]
        val right = fots[i + 1]
        val span = right.pv.point - left.pv.point
        if (span <= 0.0) {
            left.pv.value += train.value
            return
        }

        val shareRight = (x - left.pv.point) / span
        left.pv.value += train.value * (1.0 - shareRight)
        right.pv.value += train.value * shareRight
    }
}
