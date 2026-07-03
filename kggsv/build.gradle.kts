plugins {
    id("java")
    id("com.github.johnrengelman.shadow")
}

dependencies {
    implementation(project(":kggcore"))
}

tasks.jar {
    enabled = false
}

tasks.shadowJar {
    archiveBaseName.set("kggsv")
    archiveClassifier.set("")
    archiveVersion.set("")

    manifest {
        attributes["Main-Class"] = "edu.sysu.pmglab.kggsv.SetupApplication"
    }

    mergeServiceFiles()
}