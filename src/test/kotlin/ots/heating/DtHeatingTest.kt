package ots.heating

import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertThrows
import org.junit.jupiter.api.Assertions.assertTrue
import org.junit.jupiter.api.DisplayName
import org.junit.jupiter.api.Test
import org.junit.jupiter.params.ParameterizedTest
import org.junit.jupiter.params.provider.ValueSource
import kotlin.math.abs

@DisplayName("Тепловая модель ДТ: простые свойства")
class DtHeatingTest {

    private data class Record(
        val current: DT_current,
        val temp: DT_temp,
        val sec: Double,
        val stepSec: Double
    )

    private class Collector : DtHeatingInfoStorage {
        val records = mutableListOf<Record>()

        override fun append(current: DT_current, temp: DT_temp, sec: Double, stepSec: Double) {
            // temp_C переиспользуется моделью, поэтому сохраняем копию.
            records += Record(current, temp.copy(), sec, stepSec)
        }
    }

    private fun model(
        initialC: Double = 20.0,
        extC: Double = 20.0,
        cloud: Double = 0.0,
        wind: Double = 0.0,
        sun: Double = 0.0
    ): DT {
        val type = сreate_dt("DT-0.6-1000")
        val ht = create_heat_transfer(
            _ext_temp = extC,
            _cloud = cloud,
            _wind = wind,
            _sun_radiation = sun
        )
        return DT(create_dt_initial_temp(initialC), type, ht)
    }

    private fun run(dt: DT, current: DT_current, writeEvery: Int = 10): List<Record> {
        val collector = Collector()
        dt.calc(current, collector, writeEvery)
        return collector.records
    }

    private fun assertFinite(temp: DT_temp) {
        val values = mapOf(
            "coil" to temp.coil,
            "oil" to temp.oil,
            "core" to temp.core,
            "body" to temp.body
        )
        values.forEach { (name, value) ->
            assertTrue(value.isFinite(), "$name не конечно: $value")
        }
    }

    @ParameterizedTest
    @ValueSource(doubles = [0.0, 10.0, 100.0, 1000.0, 3000.0])
    fun `температуры конечны при любом токе`(rms: Double) {
        val records = run(model(), DT_current(rms, 60))
        assertTrue(records.isNotEmpty(), "нет записей для тока $rms")
        records.forEach { assertFinite(it.temp) }
        val last = records.last()
        assertTrue(last.sec >= 60.0 - 1e-9, "модельное время ${last.sec}")
        records.zipWithNext().forEach { (a, b) ->
            assertTrue(b.sec >= a.sec, "время убывает: ${a.sec} -> ${b.sec}")
        }
    }

    @Test
    fun `больший ток сильнее нагревает обмотку`() {
        val low = run(model(), DT_current(500.0, 60)).last().temp.coil
        val high = run(model(), DT_current(1500.0, 60)).last().temp.coil
        assertTrue(high > low, "coil: 500 A -> $low, 1500 A -> $high")
    }

    @Test
    fun `при нулевом токе температуры не растут`() {
        val records = run(
            model(initialC = 80.0, extC = 20.0),
            DT_current(0.0, 120)
        )
        val last = records.last().temp
        assertFinite(last)
        assertTrue(last.coil < 80.0, "coil=${last.coil}")
        assertTrue(last.oil < 80.0, "oil=${last.oil}")
        assertTrue(last.core < 80.0, "core=${last.core}")
        assertTrue(last.body < 80.0, "body=${last.body}")
    }

    @Test
    fun `несколько интервалов накапливают модельное время`() {
        val dt = model()
        val collector = Collector()
        dt.calc(
            arrayOf(
                DT_current(100.0, 20),
                DT_current(200.0, 30)
            ),
            collector
        )
        val last = collector.records.last()
        assertEquals(50.0, last.sec, 1e-9)
        assertEquals(30.0, last.stepSec, 1e-9)
        collector.records.zipWithNext().forEach { (a, b) ->
            assertTrue(b.sec >= a.sec, "время убывает: ${a.sec} -> ${b.sec}")
        }
    }

    @Test
    fun `clearModelingSec сбрасывает модельное время`() {
        val dt = model()
        val first = Collector()
        dt.calc(DT_current(100.0, 20), first, writeDataEverySec = 10)
        assertEquals(20.0, first.records.last().sec, 1e-9)

        dt.clearModelingSec()
        val second = Collector()
        dt.calc(DT_current(100.0, 10), second, writeDataEverySec = 10)
        assertEquals(10.0, second.records.last().sec, 1e-9)
    }

    @Test
    fun `разбиение интервала не меняет результат`() {
        val one = Collector()
        model().calc(DT_current(1000.0, 100), one)

        val ten = Collector()
        model().calc(List(10) { DT_current(1000.0, 10) }, ten)

        val a = one.records.last().temp
        val b = ten.records.last().temp
        assertFinite(a)
        assertFinite(b)
        assertTrue(abs(a.coil - b.coil) < 0.01, "coil: ${a.coil} vs ${b.coil}")
        assertTrue(abs(a.oil - b.oil) < 0.01, "oil: ${a.oil} vs ${b.oil}")
        assertTrue(abs(a.core - b.core) < 0.01, "core: ${a.core} vs ${b.core}")
        assertTrue(abs(a.body - b.body) < 0.01, "body: ${a.body} vs ${b.body}")
    }

    @Test
    fun `при постоянном токе нагрев замедляется`() {
        val records = run(model(), DT_current(1000.0, 600), writeEvery = 60)
        assertTrue(records.size >= 3, "мало записей: ${records.size}")
        val n = records.size
        val dLast = abs(records[n - 1].temp.coil - records[n - 2].temp.coil)
        val dPrev = abs(records[n - 2].temp.coil - records[n - 3].temp.coil)
        assertTrue(
            dLast <= dPrev + 1e-6,
            "нагрев не замедляется: dPrev=$dPrev, dLast=$dLast"
        )
    }

    @Test
    fun `фабрики создают согласованные данные`() {
        val temp = create_dt_initial_temp(20.0)
        assertEquals(293.005, temp.coil, 1e-9)
        assertEquals(temp.coil, temp.oil, 0.0)
        assertEquals(temp.coil, temp.core, 0.0)
        assertEquals(temp.coil, temp.body, 0.0)

        val ht = create_heat_transfer(
            _ext_temp = 20.0,
            _cloud = 0.8,
            _wind = 1.5,
            _sun_radiation = 600.0
        )
        assertEquals(293.00001, ht.external_temp, 1e-9)
        assertEquals(0.8, ht.cloud, 0.0)
        assertEquals(1.5, ht.wind, 0.0)
        assertEquals(600.0, ht.sun_radiation, 0.0)
    }

    @Test
    fun `неизвестный тип ДТ отвергается`() {
        assertThrows(Exception::class.java) { сreate_dt("unknown") }
    }
}
