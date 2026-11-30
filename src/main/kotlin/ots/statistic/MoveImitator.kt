package ots.statistic

import ots.calc.Compute
import ots.calc.PV

/**
 * Имитирует движение поездов по участку пути, т.е. перемещение ЭПС
 * Был необходим для оталадки класса обработки результатов расчета ОТС, т.е. класса Data
 *---------!!Непосредственно для расчета  ОТС НЕ_используется!!--------------
 *
 * @param cmp Класс расчета ОТС
 * @param eps Массив поездов на каждом пути: на первом пути расположены поезда из eps[0], на втором esp[1], etc. Если на пути нет поездов- то передать пустой имассив, может позже в нем поезда появятся
 * @param dEps смещение поезда за один расчетный шаг
 * @param wrap true - поезд, дошедший до границы сетки, переносится на
 * противоположную границу; false - положение ограничивается границей
 * (поезд проезжает зону один раз и останавливается).
 */
class MoveImitator(
    private val cmp: Compute,
    private val eps: Array<Array<PV>>,
    private val dEps: Double,
    private val wrap: Boolean = true
) {
    init {
        require(eps.size == cmp.tracks.size) {
            "Количество массивов ЭПС (${eps.size}) должно совпадать с количеством путей (${cmp.tracks.size})"
        }
    }

    /**
     * Сдвигает все поезда на dEps, не выполняя расчёт мгновенной схемы.
     *
     * Нужен, когда между сдвигом и расчётом требуется дополнительная
     * подготовка исходных данных, например пересчёт токов ФОТ по
     * положению ЭПС в [AcFotSplitter].
     */
    fun move() {
        eps.forEachIndexed { i, trains ->
            val mesh = cmp.tracks[i].mesh
            trains.forEach { train ->
                train.point += dEps
                if (wrap) {
                    if (train.point > mesh.endX) {
                        train.point = mesh.startX
                    } else if (train.point < mesh.startX) {
                        train.point = mesh.endX
                    }
                } else {
                    train.point = train.point.coerceIn(mesh.startX, mesh.endX)
                }
            }
        }
    }

    /**
     * Проводит один этап моделирования:
     * считает текущую схему, затем сдвигает поезда на dEps.
     *
     * @return true, если расчёт текущей схемы выполнен; при false поезда
     * не сдвигаются, чтобы не продолжать моделирование по неверным данным.
     */
    fun tic(): Boolean {
        if (!cmp.calcOts()) return false
        move()
        return true
    }
}
