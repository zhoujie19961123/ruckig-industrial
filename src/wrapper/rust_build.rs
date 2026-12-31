fn main() {
    let mut build = cxx_build::bridge("src/wrapper/rust.rs");
    build
        .include("include")
        .include("src/wrapper")
        .file("src/ruckig/brake.cpp")
        .file("src/ruckig/position_first_step1.cpp")
        .file("src/ruckig/position_first_step2.cpp")
        .file("src/ruckig/position_second_step1.cpp")
        .file("src/ruckig/position_second_step2.cpp")
        .file("src/ruckig/position_third_step1.cpp")
        .file("src/ruckig/position_third_step2.cpp")
        .file("src/ruckig/velocity_second_step1.cpp")
        .file("src/ruckig/velocity_second_step2.cpp")
        .file("src/ruckig/velocity_third_step1.cpp")
        .file("src/ruckig/velocity_third_step2.cpp")
        .std("c++17");

    if std::env::var_os("CARGO_FEATURE_CLOUD").is_some() {
        build
            .include("third_party")
            .file("src/ruckig/cloud_client.cpp")
            .define("WITH_CLOUD_CLIENT", Some("ON"));
    }

    build.compile("ruckig");

    println!("cargo:rerun-if-changed=include/ruckig");
    println!("cargo:rerun-if-changed=src/ruckig");
    println!("cargo:rerun-if-changed=src/wrapper");
}
