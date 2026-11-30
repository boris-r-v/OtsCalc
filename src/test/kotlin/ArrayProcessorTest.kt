import org.junit.jupiter.api.Assertions.assertArrayEquals
import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertThrows
import org.junit.jupiter.api.Assertions.assertTrue
import org.junit.jupiter.api.DisplayName
import org.junit.jupiter.api.Test
import kotlin.math.sqrt

@DisplayName("Потоковая обработка истории ArrayProcessor")
class ArrayProcessorTest {

    private fun config(
        mean: Boolean = false,
        stdDev: Boolean = false,
        max: Boolean = false,
        min: Boolean = false,
        positiveMean: Boolean = false,
        rmsWindows: List<Int> = emptyList()
    ) = ArrayProcessor.ProcessingConfig(
        calculateMean = mean,
        calculateStdDev = stdDev,
        calculateMax = max,
        calculateMin = min,
        calculatePositiveMean = positiveMean,
        rmsConfigs = rmsWindows.map { ArrayProcessor.RmsConfig(it) }
    )

    private fun assertArrayClose(expected: DoubleArray?, actual: DoubleArray?, tol: Double = 1e-12) {
        requireNotNull(expected) { "ожидаемый массив null" }
        requireNotNull(actual) { "фактический массив null" }
        assertArrayEquals(expected, actual, tol)
    }

    @Test
    fun `известный пример считается правильно`() {
        val processor = ArrayProcessor(
            3,
            config(
                mean = true, stdDev = true, max = true, min = true,
                positiveMean = true, rmsWindows = listOf(2)
            )
        )
        processor.processArray(doubleArrayOf(1.0, 2.0, 3.0))
        processor.processArray(doubleArrayOf(3.0, 2.0, 1.0))

        val result = processor.getResult()
        assertArrayClose(doubleArrayOf(2.0, 2.0, 2.0), result.mean)
        assertArrayClose(doubleArrayOf(1.0, 0.0, 1.0), result.stdDev)
        assertArrayClose(doubleArrayOf(3.0, 2.0, 3.0), result.max)
        assertArrayClose(doubleArrayOf(1.0, 2.0, 1.0), result.min)
        assertArrayClose(doubleArrayOf(2.0, 2.0, 2.0), result.positiveMean)
        assertArrayClose(
            doubleArrayOf(sqrt(5.0), 2.0, sqrt(5.0)),
            result.rmsResults["rms_2"]
        )
    }

    @Test
    fun `положительное среднее считается только по положительным значениям`() {
        val processor = ArrayProcessor(3, config(mean = true, positiveMean = true))
        processor.processArray(doubleArrayOf(-1.0, 0.0, 2.0))
        processor.processArray(doubleArrayOf(3.0, -2.0, 1.0))

        val result = processor.getResult()
        assertArrayClose(doubleArrayOf(1.0, -1.0, 1.5), result.mean)
        assertArrayClose(doubleArrayOf(3.0, 0.0, 1.5), result.positiveMean)
    }

    @Test
    fun `потоковый расчёт совпадает с пакетным`() {
        val arrays = generateTestArrays(
            arrayLength = 5,
            numArrays = 100,
            amplitude = 2.0,
            constant = 1.0,
            frequency = 0.02
        )
        val windows = listOf(10, 20, 40)
        val processor = ArrayProcessor(
            5,
            config(
                mean = true, stdDev = true, max = true, min = true,
                positiveMean = true, rmsWindows = windows
            )
        )
        arrays.forEach { processor.processArray(it) }
        val expected = calculateExpectedResults(arrays, windows)
        val actual = processor.getResult()

        assertArrayClose(expected.mean, actual.mean)
        assertArrayClose(expected.stdDev, actual.stdDev)
        assertArrayClose(expected.max, actual.max)
        assertArrayClose(expected.min, actual.min)
        assertArrayClose(expected.positiveMean, actual.positiveMean)
        assertEquals(expected.rmsResults.keys, actual.rmsResults.keys)
        expected.rmsResults.forEach { (key, value) ->
            assertArrayClose(value, actual.rmsResults[key])
        }
        assertEquals(100, processor.getProcessedCount())
        assertEquals(0, processor.getFailedCount())
        assertEquals(100, processor.getTotalSteps())
    }

    @Test
    fun `окно RMS больше числа успешных шагов даёт ноль`() {
        val processor = ArrayProcessor(2, config(rmsWindows = listOf(3)))
        processor.processArray(doubleArrayOf(1.0, 2.0))
        processor.processArray(doubleArrayOf(3.0, 4.0))
        assertArrayClose(
            doubleArrayOf(0.0, 0.0),
            processor.getResult().rmsResults["rms_3"]
        )
    }

    @Test
    fun `неудачные шаги не участвуют в статистике`() {
        val processor = ArrayProcessor(
            2,
            config(mean = true, max = true, rmsWindows = listOf(2))
        )
        processor.processArray(doubleArrayOf(1.0, 2.0))
        processor.processArray(doubleArrayOf(100.0, 100.0), ok = false)
        processor.processArray(doubleArrayOf(3.0, 4.0))

        val result = processor.getResult()
        assertArrayClose(doubleArrayOf(2.0, 3.0), result.mean)
        assertArrayClose(doubleArrayOf(3.0, 4.0), result.max)
        assertArrayClose(
            doubleArrayOf(sqrt(5.0), sqrt(10.0)),
            result.rmsResults["rms_2"]
        )
        assertEquals(2, processor.getProcessedCount())
        assertEquals(1, processor.getFailedCount())
        assertEquals(3, processor.getTotalSteps())
        assertEquals(listOf(2), processor.getFailedSteps())
    }

    @Test
    fun `reset очищает накопители и счётчики`() {
        val processor = ArrayProcessor(2, config(mean = true))
        processor.processArray(doubleArrayOf(1.0, 2.0))
        processor.markFailed()
        assertEquals(1, processor.getProcessedCount())
        assertEquals(1, processor.getFailedCount())
        assertEquals(listOf(2), processor.getFailedSteps())

        processor.reset()
        assertEquals(0, processor.getProcessedCount())
        assertEquals(0, processor.getFailedCount())
        assertEquals(0, processor.getTotalSteps())
        assertTrue(processor.getFailedSteps().isEmpty())
        assertThrows(IllegalArgumentException::class.java) { processor.getResult() }

        processor.processArray(doubleArrayOf(5.0, 6.0))
        assertArrayClose(doubleArrayOf(5.0, 6.0), processor.getResult().mean)
    }

    @Test
    fun `неверный размер массива отвергается`() {
        val processor = ArrayProcessor(3, config(mean = true))
        assertThrows(IllegalArgumentException::class.java) {
            processor.processArray(doubleArrayOf(1.0, 2.0))
        }
        assertThrows(IllegalArgumentException::class.java) {
            processor.processArray(doubleArrayOf(1.0), ok = false)
        }
    }

    @Test
    fun `getResult до обработки отвергается`() {
        val processor = ArrayProcessor(2, config(mean = true))
        assertThrows(IllegalArgumentException::class.java) { processor.getResult() }
        assertEquals(0, processor.getFailedCount())
    }

    @Test
    fun `потоковая обработка без истории не накапливает histU`() {
        val calc = ots.oneTrackCompute()
        val track = calc.tracks[0]
        val processor = ArrayProcessor(track.U.size, config(mean = true, max = true))
        repeat(3) {
            assertTrue(calc.calcOts(recordHistory = false))
            processor.processArray(DoubleArray(track.U.size) { track.U[it].mod })
        }

        assertEquals(3, processor.getProcessedCount())
        assertEquals(0, track.histU[0].size)
        assertEquals(0, track.histI[0].size)
        assertTrue(track.histOk.isEmpty())
        assertTrue(processor.getResult().mean!!.all { it.isFinite() })
    }
}
