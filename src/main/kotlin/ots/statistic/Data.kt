package ots.statistic

import ots.calc.Track
import java.io.File
import kotlin.math.absoluteValue
import kotlin.math.pow
import kotlin.math.sqrt

/**
 * Класс со статистикой по одному пути, данные распределены по узлам сетки пути
 * Исторические данные на основании которых собирается статистика храняться в класе Track
 * @param track массив путей
 * @param rmsWindow количество шагов расчета за который расчитывать RMS
 * @property maxU массив максимальных значений напряжений в узлах сетки
 * @property minU массив минимальны значений напряжений в узлах сетки
 * @property avrU массив средних арифметических значений напряжений в узлах сетки
 * @property skoU массив среднеквадратичных отклонений от среднего значения напряжений в узлах сетки
 * @property posAvrU массив положительных средних арифметических значений напряжений в узлах сетки, полезно для оценки потенциальной опасности электрокоррозии рельсов и железобетонных контрукций
 * @property exContactU доля времени (в %) когда было приевышено максимальное напряжения прикосновения к рельсу
 * @property maxSU массив максимальных значений напряжений статистического корридора в узлах сетки, значение напряжения попавшие в диапаон (avrU, avrU+1.5*skoU]
 * @property minSU массив минимальны значений напряжений статистического корридора в узлах сетки, значение напряжения попавшие в диапаон (avrU, avrU-1.5*skoU]
 * @property maxI массив максимальных значений тока в каждом узле сетки
 * @property rmsI массив действующих значение тока за rmsWindow шагов расчета в каждом узле сетки
 */

@Suppress("NAME_SHADOWING")
class TrackStat(track: Track, rmsWindow: Int) {
    internal val size = track.mesh.size
    internal val maxU: Array<Double> = Array(size) {0.0}
    internal val minU: Array<Double> = Array(size) {0.0}
    internal val avrU: Array<Double> = Array(size) {0.0}
    internal val skoU: Array<Double> = Array(size) {0.0}
    internal val posAvrU: Array<Double> = Array(size) {0.0}
    internal val exContactU: Array<Double> = Array(size) {0.0}
    internal val maxSU: Array<Double> = Array(size) {0.0}
    internal val minSU: Array<Double> = Array(size) {0.0}
    internal val rmsI: Array<Double> = Array(size) {0.0}
    internal val maxI: Array<Double> = Array(size) {0.0}
    /**
     * Допустимая величина потенцила рельсов,
     * равно допустимое напряжение прикосновения на теле человека (75 В) деленное на коэффициент прикосновения (примерно 0.5)
     */
    private val railMaxAllowedU: Double = 75.0/0.5 //допустимое напряжение в рельсах, В
    /**
     * В методе инициализации проходит вся магия приготовления/расчета статистики
     */
    init {
        //обработка по напряжению
        track.histU.forEachIndexed { i, fullSeries -> // i- номер узла сетки, fullSeries - значения по времени в данном узле
            // Неудачные шаги помечены в histOk. Их значения (обычно
            // предыдущие) не участвуют в статистике, но сама временная
            // сетка истории остаётся непрерывной.
            val indices = fullSeries.indices.filter { track.histOk.getOrNull(it) != false }
            if (indices.isEmpty()) {
                throw IllegalStateException(
                    "Нет успешных расчётов для узла $i пути ${track.name}"
                )
            }
            val series = indices.map { fullSeries[it] }
            var sumOfUArray = 0.0  // накапливаемое суммарное напряжение, В
            var sumOfPosUArray = 0.0 // то же самое, только при положительном значении
            var countPosU = 0 // число положительных отсчётов
            var min = series[0].mod // минимальное напряжение, В
            var max = series[0].mod // максимальное напряжение, В
            val size = series.size  // количество успешных точек по времени
            var moreThenAllowedU = 0 // количество превышений допустимого напряжения
            //поиск максимума max, минимума min, суммированного напряжения sumOfUArray,
            // суммированного положительного напряжения sumOfPosUArray, количества превышений moreThenAllowedU
            series.forEach{ real ->
                val mod = real.mod
                if (mod < min)
                    min = mod
                if (mod > max)
                    max = mod
                sumOfUArray += mod
                // Для коррозионной опасности важно положительное напряжение
                // (действительная часть), а не модуль: модуль всегда >= 0.
                if (real.re > 0) {
                    sumOfPosUArray += real.re
                    countPosU++
                }
                if ( mod.absoluteValue > railMaxAllowedU ){
                    moreThenAllowedU += 1
                }
            }
            //записываем найденные в iый узел
            maxU[i] = max
            minU[i] = min
            avrU[i] = sumOfUArray / size //среднее напряжение
            // Среднее по положительным отсчётам — так же, как
            // ArrayProcessor.calculatePositiveMean.
            posAvrU[i] = if (countPosU > 0) sumOfPosUArray / countPosU else 0.0
            exContactU[i] = 100.0 * moreThenAllowedU / size //доля превышения от всего времени в %
            //расчет СКО напряжения и статистического коридора
            val arv = avrU[i]
            var sumOfDiffSq = 0.0
            series.forEach { real -> //сумма квадратов
                sumOfDiffSq += (arv - real.mod).pow(2.0)
            }
            skoU[i] = sqrt( sumOfDiffSq / size ) //СКО
            maxSU[i] = avrU[i] + 1.5 * skoU[i] //статистический коридор
            minSU[i] = avrU[i] - 1.5 * skoU[i]
        }

        //обработка по току
        track.histI.forEachIndexed { i, fullSeries ->
            val indices = fullSeries.indices.filter { track.histOk.getOrNull(it) != false }
            if (indices.isEmpty()) {
                throw IllegalStateException(
                    "Нет успешных расчётов для узла $i пути ${track.name}"
                )
            }
            val series = indices.map { fullSeries[it] }
            //расчет максимального тока maxI и максимального эффективного тока maxRMS
            maxI[i] = series[0].mod.absoluteValue
            var rms = 0.0
            val size = series.size
            if (rmsWindow >= size)
                throw Exception("Размер окна RMS должен быть меньше количества успешных расчётов (${size})")
            // первые значения в размер окна rmsWindow это начальное maxRMS пока это просто сумма квадратов
            for ( ii in 0 until rmsWindow){
                val mod = series[ii].mod
                rms += mod.pow(2.0)
                if (mod.absoluteValue > maxI[i]){
                    maxI[i] = mod.absoluteValue
                }
            }
            var maxRMS = rms
            // все следующие значения
            for ( ii in rmsWindow until size){
                val mod = series[ii].mod
                rms = rms - series[ii - rmsWindow].mod.pow(2.0) + mod.pow(2.0) // плюс текущее значение, минус значение с позицией размера окна назад
                if (rms > maxRMS) {
                    maxRMS = rms
                }
                if (mod.absoluteValue > maxI[i]){
                    maxI[i] = mod.absoluteValue
                }
            }
            rmsI[i] = sqrt( maxRMS/rmsWindow ) // делим на размер окна, извлекаем корень
        }
    }
}

/**
 * Класс собирающий статистику
 * Сбор статистики происходит в момент создания объекта, в конструкторах TrackStat
 * @param tracks Массив путей по которым нужно собрать статистику
 */
class Data (tracks: Array<Track> ) {
    private val data = Array(tracks.size){ i -> TrackStat(tracks[i], 5) }

    /**
     * Функция распечатывает статистку по указанному пути
     * @param track индекс пути в массиве путей
     */
    fun print(track: Int){
        println("track${track}.maxU: ${data[track].maxU.contentDeepToString()} " )
        println("track${track}.avrU: ${data[track].avrU.contentDeepToString()} " )
        println("track${track}.posArvU: ${data[track].posAvrU.contentDeepToString()} " )
        println("track${track}.mimU: ${data[track].minU.contentDeepToString()} " )
        println("track${track}.skoU: ${data[track].skoU.contentDeepToString()} " )
        println("track${track}.maxI: ${data[track].maxI.contentDeepToString()} " )
        println("track${track}.rmsI: ${data[track].rmsI.contentDeepToString()} " )
    }

    /**
     * Функция сохраняет статистику по заданному пути в указанный файл в фомате csv.
     * Каждая строка в файле содержит данные по одному узлу сетки
     */
      fun write2csv( filePath: String, trackIdx: Int ){
         File(filePath).printWriter().use { out->
             out.println("meshNode,maxU,minU,arvU,skoU,posAvrU,exContactU,maxSU,minSU,maxI,rmsI")
             val tr = data[trackIdx]
             for (i in 0 until tr.size){
                 out.println("${i},${tr.maxU[i]},${tr.minU[i]},${tr.avrU[i]},${tr.skoU[i]},${tr.posAvrU[i]},${tr.exContactU[i]},${tr.maxSU[i]},${tr.minSU[i]},${tr.maxI[i]},${tr.rmsI[i]}")
             }
         }
         println("StatData for track${trackIdx} was saved to file $filePath")
      }
}




