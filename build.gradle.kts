import org.jetbrains.kotlin.gradle.dsl.JvmTarget

plugins {
    // 2.2.x — максимальная версия Kotlin, метаданные которой читает
    // Kotlin Language Server 1.3.13 (компилятор 2.1, читает до 2.2.0).
    kotlin("jvm") version "2.2.20"
    application
}

group = "ots"
version = "1.0"

repositories {
    mavenCentral()
}

dependencies {
    // Локальные библиотеки проекта.
    // Старые kotlin-stdlib-*.jar и annotations-*.jar из lib/ исключены:
    // актуальные версии подключаются автоматически Gradle-плагином Kotlin.
    implementation(
        fileTree("lib") {
            include("*.jar")
            exclude("kotlin-stdlib*.jar")
            exclude("annotations-*.jar")
        }
    )
}

java {
    sourceCompatibility = JavaVersion.VERSION_17
    targetCompatibility = JavaVersion.VERSION_17
}

kotlin {
    compilerOptions {
        jvmTarget.set(JvmTarget.JVM_17)
    }
}

application {
    mainClass.set("MainKt")
}

// Запуск любого main-класса проекта:
//   gradlew runMain -PmainClass=MainKt
tasks.register<JavaExec>("runMain") {
    group = "application"
    description = "Запуск main-класса проекта (-PmainClass=<класс>, по умолчанию MainKt)"
    classpath = sourceSets.main.get().runtimeClasspath
    mainClass.set(providers.gradleProperty("mainClass").orElse("MainKt"))
    workingDir = projectDir
    standardInput = System.`in`
}

// Единая кодировка консоли для корректного вывода кириллицы.
tasks.withType<JavaExec>().configureEach {
    jvmArgs(
        "-Dfile.encoding=UTF-8",
        "-Dstdout.encoding=UTF-8",
        "-Dstderr.encoding=UTF-8"
    )
}
