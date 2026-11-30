import ots.calc.*
import ots.calc.Mesh
import ots.calc.Track
import ots.complex.*

/**
 * -------!!Пример расчета участка ОТС переменного тока с обратным проводом!!----------
 *
 *  Наиболее рационально принимать ОП также как длинную электрическую линию по аналогию с рельсами.
 *  Это означает что для каждого пути с обратным проводом в расчетном классе будет две длинных электрических линии: одна – рельсы, другая – ОП.
 * Никаких функциональных дополнений/изменений к классам модуля расчета ОТС переменного тока Kotlin не требуется.
 * ОТС участка тяговой сети с ОП строится на существующих расчетных классах с существующим функционалом
 * Как и рельсы пути ОП реализуется классом Track. Рельсы и ОП одного пути обязательно должны иметь общую сетку
 *
 */

/**
 * Собирает расчётный пример двухпутного участка 25 кВ с ОП.
 *
 * Вынесено из main, чтобы этим же примером можно было пользоваться
 * в бенчмарке и в проверках, не дублируя исходные данные.
 *
 * @param useCoupledSolver true - новый прямой решатель через Z^-1,
 * false - старый итерационный алгоритм с krlU.
 * @param withReturnWire true - учитывать обратные провода (ОП1, ОП2),
 * false - оставить только рельсы РР1, РР2.
 * @param mutualScale коэффициент для всех взаимных погонных сопротивлений;
 * 1.0 - исходные данные COMSOL, 0.5 - ослабленная связь.
 */
fun buildReturnWireCase(
    useCoupledSolver: Boolean = true,
    withReturnWire: Boolean = true,
    mutualScale: Double = 1.0
): Compute {

    /*
    Пример расчета одной мгновенной схемы
   для двухпутного участка 25 кВ с ОП
    */

    /**
     * Создать расчетные сетки.
     * Зададим начальные и конечные координаты и шаг сетки
     */
    val mesh0 = Mesh(8.0,52.0, 0.1)  // общая сетка гл. путей для Рельсов и ОП

    /**
     * Создадим массивы наведенных напряжений вдоль пути в зависимости от координаты
     * Если напряжение меняется то элементов PV может быть любое количество
     */
    val u0 = arrayOf( PV(0.0, 0.0.R) ) // для гл. путей рельсов и ОП - сетка mesh0

    /**
     * Зададим погонное сопротивление рельсов для рельсов и ОП главных путей
     */
    val r_RR = arrayOf( PV(8.0, 0.12615.R+0.5871.I) ) // рельсы
    val r_OP = arrayOf( PV(8.0, 0.1276.R+0.7150.I) ) // ОП
    /**
     * Зададим переходное сопротивление на землю для рельсов и ОП главных путей
     */
    val rp_RR = arrayOf( PV(8.0, 20.0.R) ) // рельсы
    val rp_OP = arrayOf( PV(8.0, 5.0.R) ) // ОП
    /**
     * Зададим расположение и токи фидеров отсоса для данной мгновенной схемы
     */
    val fot0 = arrayOf( PV(10.0, 700.R), PV(50.0, 500.R) ) // отсосы по первому главному пути

    /**
     * Зададим расположение и токи ЭПС
     */
    val eps0 = arrayOf( PV(15.0, 400.R), PV(48.0, 300.R) )  // гл. путь1
    val eps1 = arrayOf( PV(12.0, 300.R), PV(42.0, 350.R))  // гл. путь2


    /**
     * Пустой массив чего-то, для задания отсутствующих элементов в данной мгновенной схеме
     * Необходим технически для отсутствующих массивов в параметрах класса Track
     */
    val emp = arrayOf<PV>()

    /**
     * Создадим пути
     *  имя пути задается исключительно для удобства.
     *  Каждому пути указываем его секту, погонное продольное и переходное сопротивление, расположение отсосов(при наличии) ЭПС (при наличии), наведенные напряжения от КС.
     *  Указываем нужно ли рассчитывать сопротивления по границам сетки или они заданы явно, поля iRv0, iRvn
     */
    val trackRR1 = Track("RR1", mesh0, r_RR, rp_RR, fot0, eps0, null, null, u0 )      // рельсы гл. путь1
    val trackRR2 = Track("RR2", mesh0, r_RR, rp_RR, emp,  eps1, null, null, u0)      // рельсы гл. путь2

    val tracks = arrayListOf(trackRR1, trackRR2)

    /**
     * Создадим массив междупутных соединителей.
     * Указываем для каждого соединителя:
     * track, которые он соединяет
     * координаты, в которых соединяет track
     * сопротивление соединителя
     */
    val Rmps_RR=0.9e-3.R
    val Rmps_OP=1.5e-3.R
    val mps = arrayListOf(
        Mps(trackRR1, trackRR2, 10.0, 10.0, Rmps_RR), /*МПС соединения рельсов гл. путь1 и гл. путь 2*/
        Mps(trackRR1, trackRR2, 30.0, 30.0, Rmps_RR),
        Mps(trackRR1, trackRR2, 50.0, 50.0, Rmps_RR)
    )

    /**
     *    Далее задается междупутное взаимное сопротивление. Оно задается между путями, у которых одна общая сетка.
     *    Т.е. при взаимном сопротивлении фактически должна быть общая система координат вдоль пути.
     *    Поэтому ниже оно задано между всеми тремя главными путями и между двумя путями отходящей двухпутной ветки.
     *    Тупик имеет свою отдельную сетку и не связан с другими путями индуктивно.
     *    Также индуктивно считаются не связанными главные пути и отходящие пути второй ветки
     *    Взаимное сопротивление реализовано через классы RelativeResist и MeshRelativeResist
     */
    /*взаимные сопротивления между разными track*/
    val relRR_RR=(0.0493.R+0.3066.I)*mutualScale      //между рельсами разных путей
    val relOP_OP=(0.0493.R+0.2466.I)*mutualScale     //между ОП разных путей
    val relRR_OP_same=(0.0493.R+0.2918.I)*mutualScale      //между рельсами и ОП одного пути
    val relRR_OP_differ=(0.0493.R+0.2615.I)*mutualScale      //между рельсами и ОП разных путей

    val relativeResist = RelativeResist()   //объект хранит междупутные сопротивления
    val relMap = mutableMapOf<MRRKey, Array<PV>>(
        MRRKey(trackRR1, trackRR2) to arrayOf(PV(8.0, relRR_RR))
    )

    if (withReturnWire) {
        val trackOP1 = Track("OP1", mesh0, r_OP, rp_OP, emp, emp, null, null, u0 )      // ОП гл. путь1
        val trackOP2 = Track("OP2", mesh0, r_OP, rp_OP, emp,  emp,  null, null, u0)      // ОП гл. путь2
        tracks += trackOP1
        tracks += trackOP2

        var x = 10.0
        while (x <= 50.0) {
            mps += Mps(trackRR1, trackOP1, x, x, Rmps_OP)
            x += 5.0
        }
        x = 10.0
        while (x <= 50.0) {
            mps += Mps(trackRR2, trackOP2, x, x, Rmps_OP)
            x += 5.0
        }

        relMap[MRRKey(trackOP1, trackOP2)] = arrayOf(PV(8.0, relOP_OP))
        relMap[MRRKey(trackOP1, trackRR1)] = arrayOf(PV(8.0, relRR_OP_same))
        relMap[MRRKey(trackOP2, trackRR2)] = arrayOf(PV(8.0, relRR_OP_same))
        relMap[MRRKey(trackOP1, trackRR2)] = arrayOf(PV(8.0, relRR_OP_differ))
        relMap[MRRKey(trackOP2, trackRR1)] = arrayOf(PV(8.0, relRR_OP_differ))
    }
    relativeResist.set(MeshRelativeResist(relMap))

    /**
     * Создадим экземпляр расчетного класса для расчета мгновенной схемы
     * Заданные:
     *      положение и токи электроподвижных единиц,
     *      токи фидеров отсоса
     *      Наведенные в рельсах напряжения от контактной подвески
     * -  задают одну мгновенную схему которую можно рассчитать запустив calcOts()
     */
    return Compute (
        tracks.toTypedArray(),                           /*массив путей*/
        mps.toTypedArray(),                              /*массив междупутных соедитнителей*/
        arrayOf(mesh0),                                  /*массив сеток*/
        relativeResist,                                  /*массив межупутных сопротивдления*/
        useCoupledSolver = useCoupledSolver
    )
}

fun main() {
    println(" --------------Инициализация ОТС. Расчет влиян МПС--------------------------")
    val calc = buildReturnWireCase(useCoupledSolver = true)
    println(" ---------------------------Расчет мгновенной схемы---------------------------------------")
    println(" ")
    println(" ")
    calc.calcOts()  // расчет мгновенной схемы

    val mesh0 = calc.tracks[0].mesh
    val trackRR1 = calc.tracks[0]
    val trackRR2 = calc.tracks[1]
    val trackOP1 = calc.tracks[2]
    val trackOP2 = calc.tracks[3]

    //вывод на экран модулей напряжений и токов каждого track по сетке
    mesh0.X.forEachIndexed{i,value ->
        println(trackRR1.U[i].mod.toString()+", "+trackRR1.I[i].mod.toString()+", "+trackRR2.U[i].mod.toString()+", "+trackRR2.I[i].mod.toString()+", "
        +trackOP1.U[i].mod.toString()+", "+trackOP1.I[i].mod.toString()+", "+trackOP2.U[i].mod.toString()+", "+trackOP2.I[i].mod.toString())
    }
}
