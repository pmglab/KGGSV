plugins {
    id("java-library")
}

dependencies {
    api(fileTree("${rootDir}/lib") {
        include("*.jar")
    })
    api(fileTree("${rootDir}/lib/feather") {
        include("*.jar")
    })
}
