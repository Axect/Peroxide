fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    #[cfg(feature = "hdf5")]
    {
        let source = "src/structure/dataframe/hdf5_shim.c";
        println!("cargo:rerun-if-changed={}", source);
        let mut config = pkg_config::Config::new();
        config.atleast_version("1.10");
        let lib = config
            .cargo_metadata(false)
            .probe("hdf5")
            .expect("hdf5 requires system HDF5 development files and pkg-config");
        cc::Build::new()
            .includes(lib.include_paths)
            .file(source)
            .compile("peroxide_hdf5");
        // Emit system libraries after the shim for static linkers.
        config.cargo_metadata(true).probe("hdf5").unwrap();
    }
}
