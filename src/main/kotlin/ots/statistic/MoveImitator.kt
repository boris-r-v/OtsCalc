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
 */
class MoveImitator(
    private val cmp: Compute,
    private val eps: Array<Array<PV>>,
    private val dEps: Double )
{
    init {
        require(eps.size == cmp.tracks.size) {
            "Количество массивов ЭПС (${eps.size}) должно совпадать с количеством путей (${cmp.tracks.size})"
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

        eps.forEachIndexed { i, trains ->
            val mesh = cmp.tracks[i].mesh
            trains.forEach { train ->
                train.point += dEps
                if (train.point > mesh.endX) {
                    train.point = mesh.startX
                } else if (train.point < mesh.startX) {
                    train.point = mesh.endX
                }
            }
        }
        return true
    }
}
