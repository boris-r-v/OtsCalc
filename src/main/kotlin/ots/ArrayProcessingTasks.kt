import kotlin.math.*
import java.util.ArrayDeque

class ArrayProcessor(private val arrayLength: Int, private val config: ProcessingConfig) {
    private var processedCount = 0
    private var failedCount = 0
    private var totalSteps = 0
    private val failedSteps = ArrayList<Int>()

    // Накопители для статистик
    private val sum = DoubleArray(arrayLength)
    private val sumSquares = DoubleArray(arrayLength)
    private val maxValues = DoubleArray(arrayLength) { Double.NEGATIVE_INFINITY }
    private val minValues = DoubleArray(arrayLength) { Double.POSITIVE_INFINITY }
    private val sumPositive = DoubleArray(arrayLength)
    private val countPositive = IntArray(arrayLength)

    // Накопители для максимального RMS
    private val maxRmsBuffers = config.rmsConfigs.map { MaxRmsBuffer(arrayLength, it.windowSize) }

    data class ProcessingConfig(
        val calculateMean: Boolean = true,
        val calculateStdDev: Boolean = false,
        val calculateMax: Boolean = false,
        val calculateMin: Boolean = false,
        val calculatePositiveMean: Boolean = false,
        val rmsConfigs: List<RmsConfig> = emptyList()
    )

    data class RmsConfig(val windowSize: Int, val id: String = "rms_$windowSize")

    data class ProcessingResult(
        val mean: DoubleArray? = null,
        val stdDev: DoubleArray? = null,
        val max: DoubleArray? = null,
        val min: DoubleArray? = null,
        val positiveMean: DoubleArray? = null,
        val rmsResults: Map<String, DoubleArray> = emptyMap()
    ) {
        override fun equals(other: Any?): Boolean {
            if (this === other) return true
            if (javaClass != other?.javaClass) return false

            other as ProcessingResult

            if (mean != null) {
                if (other.mean == null) return false
                if (!mean.contentEquals(other.mean)) return false
            } else if (other.mean != null) return false

            if (stdDev != null) {
                if (other.stdDev == null) return false
                if (!stdDev.contentEquals(other.stdDev)) return false
            } else if (other.stdDev != null) return false

            if (max != null) {
                if (other.max == null) return false
                if (!max.contentEquals(other.max)) return false
            } else if (other.max != null) return false

            if (min != null) {
                if (other.min == null) return false
                if (!min.contentEquals(other.min)) return false
            } else if (other.min != null) return false

            if (positiveMean != null) {
                if (other.positiveMean == null) return false
                if (!positiveMean.contentEquals(other.positiveMean)) return false
            } else if (other.positiveMean != null) return false

            if (rmsResults.size != other.rmsResults.size) return false

            // ИСПРАВЛЕННАЯ проверка RMS результатов
            for ((key, value) in rmsResults) {
                val otherValue = other.rmsResults[key]
                if (otherValue == null || !value.contentEquals(otherValue)) {
                    return false
                }
            }

            return true
        }

        override fun hashCode(): Int {
            var result = mean?.contentHashCode() ?: 0
            result = 31 * result + (stdDev?.contentHashCode() ?: 0)
            result = 31 * result + (max?.contentHashCode() ?: 0)
            result = 31 * result + (min?.contentHashCode() ?: 0)
            result = 31 * result + (positiveMean?.contentHashCode() ?: 0)
            result = 31 * result + rmsResults.hashCode()
            return result
        }
    }

    private class MaxRmsBuffer(val arrayLength: Int, val windowSize: Int) {
        private val buffer = ArrayDeque<DoubleArray>()
        private val currentMaxRms = DoubleArray(arrayLength) { 0.0 }

        fun addArray(array: DoubleArray) {
            buffer.addLast(array.copyOf())

            // Удаляем старые значения если превысили размер окна
            if (buffer.size > windowSize) {
                buffer.removeFirst()
            }

            // Вычисляем RMS для текущего окна и обновляем максимум
            if (buffer.size >= windowSize) {
                val currentRms = calculateCurrentRms()
                for (i in currentRms.indices) {
                    if (currentRms[i] > currentMaxRms[i]) {
                        currentMaxRms[i] = currentRms[i]
                    }
                }
            }
        }

        private fun calculateCurrentRms(): DoubleArray {
            val result = DoubleArray(arrayLength)
            val sumSquares = DoubleArray(arrayLength)

            // Суммируем квадраты значений в окне
            for (array in buffer) {
                for (i in array.indices) {
                    sumSquares[i] += array[i] * array[i]
                }
            }

            // Вычисляем RMS
            for (i in result.indices) {
                result[i] = sqrt(sumSquares[i] / buffer.size)
            }

            return result
        }

        fun getMaxRms(): DoubleArray = currentMaxRms.copyOf()

        // ИСПРАВЛЕННЫЙ метод для сброса - теперь публичный
        fun reset() {
            buffer.clear()
            currentMaxRms.fill(0.0)
        }
    }

    fun processArray(array: DoubleArray) {
        require(array.size == arrayLength) {
            "Input array size ${array.size} doesn't match expected size $arrayLength"
        }
        totalSteps++
        processSuccessful(array)
    }

    private fun processSuccessful(array: DoubleArray) {
        processedCount++

        // Обновляем базовые статистики
        for (i in array.indices) {
            val value = array[i]

            // Сумма для среднего
            sum[i] += value

            // Сумма квадратов для стандартного отклонения
            sumSquares[i] += value * value

            // Максимальное значение
            if (value > maxValues[i]) {
                maxValues[i] = value
            }

            // Минимальное значение
            if (value < minValues[i]) {
                minValues[i] = value
            }

            // Положительные значения
            if (value > 0) {
                sumPositive[i] += value
                countPositive[i]++
            }
        }

        // Обновляем RMS буферы
        maxRmsBuffers.forEach { it.addArray(array) }
    }

    /**
     * Обработать шаг с явным признаком успешности.
     *
     * При [ok] = false шаг не участвует в статистике и RMS, но учитывается
     * в [getFailedCount], а его номер попадает в [getFailedSteps]. Это аналог
     * Track.histOk для потоковой обработки без сохранения всех схем.
     */
    fun processArray(array: DoubleArray, ok: Boolean) {
        require(array.size == arrayLength) {
            "Input array size ${array.size} doesn't match expected size $arrayLength"
        }
        totalSteps++
        if (!ok) {
            failedCount++
            failedSteps.add(totalSteps)
            return
        }
        processSuccessful(array)
    }

    /** Пометить шаг как неудачный, не передавая массив. */
    fun markFailed() {
        totalSteps++
        failedCount++
        failedSteps.add(totalSteps)
    }

    fun getFailedCount(): Int = failedCount

    /** Номера неудачных шагов (1-based), чтобы их можно было учесть в отчёте. */
    fun getFailedSteps(): List<Int> = failedSteps.toList()

    fun getTotalSteps(): Int = totalSteps

    fun getResult(): ProcessingResult {
        require(processedCount > 0) { "No arrays processed yet" }

        return ProcessingResult(
            mean = if (config.calculateMean) calculateMean() else null,
            stdDev = if (config.calculateStdDev) calculateStdDev() else null,
            max = if (config.calculateMax) calculateMax() else null,
            min = if (config.calculateMin) calculateMin() else null,
            positiveMean = if (config.calculatePositiveMean) calculatePositiveMean() else null,
            rmsResults = calculateRmsResults()
        )
    }

    private fun calculateMean(): DoubleArray {
        val result = DoubleArray(arrayLength)
        for (i in result.indices) {
            result[i] = sum[i] / processedCount
        }
        return result
    }

    private fun calculateStdDev(): DoubleArray {
        val result = DoubleArray(arrayLength)
        for (i in result.indices) {
            val mean = sum[i] / processedCount
            val variance = (sumSquares[i] / processedCount) - (mean * mean)
            result[i] = sqrt(variance.coerceAtLeast(0.0))
        }
        return result
    }

    private fun calculateMax(): DoubleArray = maxValues.copyOf()

    private fun calculateMin(): DoubleArray = minValues.copyOf()

    private fun calculatePositiveMean(): DoubleArray {
        val result = DoubleArray(arrayLength)
        for (i in result.indices) {
            result[i] = if (countPositive[i] > 0) {
                sumPositive[i] / countPositive[i]
            } else {
                0.0
            }
        }
        return result
    }

    private fun calculateRmsResults(): Map<String, DoubleArray> {
        return config.rmsConfigs.mapIndexed { index, rmsConfig ->
            rmsConfig.id to maxRmsBuffers[index].getMaxRms()
        }.toMap()
    }

    fun reset() {
        processedCount = 0
        failedCount = 0
        totalSteps = 0
        failedSteps.clear()

        sum.fill(0.0)
        sumSquares.fill(0.0)
        maxValues.fill(Double.NEGATIVE_INFINITY)
        minValues.fill(Double.POSITIVE_INFINITY)
        sumPositive.fill(0.0)
        countPositive.fill(0)

        // ИСПРАВЛЕННЫЙ вызов - используем публичный метод reset()
        maxRmsBuffers.forEach { it.reset() }
    }

    fun getProcessedCount(): Int = processedCount
}

// Функция для генерации тестовых данных на основе синуса + константа
fun generateTestArrays(
    arrayLength: Int,
    numArrays: Int,
    amplitude: Double = 1.0,
    constant: Double = 0.0,
    frequency: Double = 1.0
): List<DoubleArray> {
    val arrays = mutableListOf<DoubleArray>()

    for (n in 0 until numArrays) {
        val array = DoubleArray(arrayLength) { i ->
            val x = 2 * PI * n.toDouble() * frequency + 2 * PI * i.toDouble() / numArrays
            constant + amplitude * sin(x)
        }
//        println(array.contentToString())
        arrays.add(array)
    }

    return arrays
}

// Функция для расчета ожидаемых результатов аналитически
fun calculateExpectedResults(
    arrays: List<DoubleArray>,
    rmsWindowSizes: List<Int>
): ArrayProcessor.ProcessingResult {
    val arrayLength = arrays[0].size
    val numArrays = arrays.size

    // Среднее значение
    val mean = DoubleArray(arrayLength) { i ->
        var sum = 0.0
        for (j in 0 until numArrays) {
            sum += arrays[j][i]
        }
        sum / numArrays
    }

    // Стандартное отклонение
    val stdDev = DoubleArray(arrayLength) { i ->
        val avg = mean[i]
        var sumSq = 0.0
        for (j in 0 until numArrays) {
            val diff = arrays[j][i] - avg
            sumSq += diff * diff
        }
        val variance = sumSq / numArrays
        sqrt(variance)
    }

    // Максимальное значение
    val max = DoubleArray(arrayLength) { i ->
        var maxVal = Double.NEGATIVE_INFINITY
        for (j in 0 until numArrays) {
            if (arrays[j][i] > maxVal) {
                maxVal = arrays[j][i]
            }
        }
        maxVal
    }

    // Минимальное значение
    val min = DoubleArray(arrayLength) { i ->
        var minVal = Double.POSITIVE_INFINITY
        for (j in 0 until numArrays) {
            if (arrays[j][i] < minVal) {
                minVal = arrays[j][i]
            }
        }
        minVal
    }

    // Среднее положительное значение
    val positiveMean = DoubleArray(arrayLength) { i ->
        var sumPos = 0.0
        var countPos = 0
        for (j in 0 until numArrays) {
            if (arrays[j][i] > 0) {
                sumPos += arrays[j][i]
                countPos++
            }
        }
        if (countPos > 0) sumPos / countPos else 0.0
    }

    // Максимальный RMS для каждого размера окна
    val rmsResults = mutableMapOf<String, DoubleArray>()

    for (windowSize in rmsWindowSizes) {
        val maxRms = DoubleArray(arrayLength) { i ->
            var globalMaxRms = 0.0

            // Перебираем все возможные окна размера windowSize
            for (start in 0..numArrays - windowSize) {
                var sumSquares = 0.0
                for (j in start until start + windowSize) {
                    sumSquares += arrays[j][i] * arrays[j][i]
                }
                val rms = sqrt(sumSquares / windowSize)
                if (rms > globalMaxRms) {
                    globalMaxRms = rms
                }
            }

            globalMaxRms
        }

        rmsResults["rms_$windowSize"] = maxRms
    }

    return ArrayProcessor.ProcessingResult(
        mean = mean,
        stdDev = stdDev,
        max = max,
        min = min,
        positiveMean = positiveMean,
        rmsResults = rmsResults
    )
}

// Функция для сравнения результатов с допустимой погрешностью
fun compareResults(
    actual: ArrayProcessor.ProcessingResult,
    expected: ArrayProcessor.ProcessingResult,
    tolerance: Double = 1e-10
): Boolean {
    fun compareArrays(arr1: DoubleArray?, arr2: DoubleArray?, name: String): Boolean {
        if (arr1 == null && arr2 == null) return true
        if (arr1 == null || arr2 == null) {
            println("$name: один массив null, другой - нет")
            return false
        }
        if (arr1.size != arr2.size) {
            println("$name: размеры массивов не совпадают")
            return false
        }

        for (i in arr1.indices) {
            if (abs(arr1[i] - arr2[i]) > tolerance) {
                println("$name: несовпадение в элементе $i: ${arr1[i]} != ${arr2[i]}")
                return false
            }
        }
        return true
    }

    val meanOk = compareArrays(actual.mean, expected.mean, "Среднее")
    val stdDevOk = compareArrays(actual.stdDev, expected.stdDev, "Стандартное отклонение")
    val maxOk = compareArrays(actual.max, expected.max, "Максимум")
    val minOk = compareArrays(actual.min, expected.min, "Минимум")
    val positiveMeanOk = compareArrays(actual.positiveMean, expected.positiveMean, "Среднее положительных")

    // Проверка RMS результатов
    val rmsOk = actual.rmsResults.size == expected.rmsResults.size
    if (!rmsOk) {
        println("Количество RMS результатов не совпадает")
        return false
    }

    // ИСПРАВЛЕННАЯ проверка RMS результатов
    for ((key, actualRms) in actual.rmsResults) {
        val expectedRms = expected.rmsResults[key]
        if (expectedRms == null) {
            println("RMS ключ '$key' не найден в ожидаемых результатах")
            return false
        }
        if (!actualRms.contentEquals(expectedRms)) {
            println("RMS результаты для ключа '$key' не совпадают")
            return false
        }
    }

    return meanOk && stdDevOk && maxOk && minOk && positiveMeanOk && rmsOk
}

fun main() {
    println("=== Верификация расчетного класса ===\n")

    // Параметры теста
    val arrayLength = 5
    val numArrays = 100
    val amplitude = 2.0
    val constant = 1.0
    val frequency = 0.02

    // Генерация тестовых данных
    val testArrays = generateTestArrays(arrayLength, numArrays, amplitude, constant, frequency)

    println("Сгенерировано ${testArrays.size} массивов длиной $arrayLength")
    println("Параметры сигнала: амплитуда=$amplitude, константа=$constant, частота=$frequency")

    // Расчет ожидаемых результатов аналитически
    val rmsWindowSizes = listOf(10, 20, 40)
    val expectedResults = calculateExpectedResults(testArrays, rmsWindowSizes)

    // Настройка процессора
    val config = ArrayProcessor.ProcessingConfig(
        calculateMean = true,
        calculateStdDev = true,
        calculateMax = true,
        calculateMin = true,
        calculatePositiveMean = true,
        rmsConfigs = rmsWindowSizes.map { ArrayProcessor.RmsConfig(it) }
    )

    val processor = ArrayProcessor(arrayLength, config)

    // Обработка массивов
    testArrays.forEach { array ->
        processor.processArray(array)
    }

    // Получение результатов от процессора
    val actualResults = processor.getResult()

    // Сравнение результатов
    val isCorrect = compareResults(actualResults, expectedResults, tolerance = 1e-8)

    println("\n=== Результаты верификации ===")
    if (isCorrect) {
        println("✓ Все расчеты выполнены корректно!")
    } else {
        println("✗ Обнаружены расхождения в расчетах")
    }

    // Вывод подробных результатов для проверки
    println("\n=== Детальные результаты ===")

    println("Обработано массивов: ${processor.getProcessedCount()}")

    actualResults.mean?.let {
        println("Среднее: ${it.joinToString { "%.6f".format(it) }}")
    }

    actualResults.stdDev?.let {
        println("Стандартное отклонение: ${it.joinToString { "%.6f".format(it) }}")
    }

    actualResults.max?.let {
        println("Максимум: ${it.joinToString { "%.6f".format(it) }}")
    }

    actualResults.min?.let {
        println("Минимум: ${it.joinToString { "%.6f".format(it) }}")
    }

    actualResults.positiveMean?.let {
        println("Среднее положительных: ${it.joinToString { "%.6f".format(it) }}")
    }

    actualResults.rmsResults.forEach { (id, values) ->
        println("Максимальный RMS ($id): ${values.joinToString { "%.6f".format(it) }}")
    }

    // Тест сброса
    println("\n=== Тест сброса ===")
    processor.reset()
    println("После сброса обработано массивов: ${processor.getProcessedCount()}")

    // Обработка одного массива после сброса
    processor.processArray(doubleArrayOf(1.0, 2.0, 3.0, 4.0, 5.0))
    val afterResetResult = processor.getResult()
    println("После сброса и одного массива - Среднее: ${afterResetResult.mean?.joinToString()}")
}