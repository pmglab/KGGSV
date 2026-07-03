import org.gradle.jvm.tasks.Jar

plugins {
    id("com.github.johnrengelman.shadow") version "8.1.1" apply false
}

allprojects {
    group = "edu.sysu.pmglab"
    version = "1.0"

    repositories {
        mavenCentral()
    }
}

subprojects {
    apply(plugin = "java")
}

// dist 输出
tasks.register<Copy>("dist") {
    val shadowTasks = subprojects.mapNotNull { sub ->
        sub.tasks.findByName("shadowJar")?.let { sub.tasks.named("shadowJar") }
    }

    dependsOn(shadowTasks)

    from(subprojects.mapNotNull { sub ->
        if (sub.tasks.findByName("shadowJar") != null) {
            sub.layout.buildDirectory.dir("libs")
        } else null
    })

    into(layout.projectDirectory.dir("dist"))

    rename { it.replace("-${project.version}", "") }
}

