{
  description = "Dev environment for Mt-KaHyPar - Multi-Threaded Karlsruhe Graph and Hypergraph Partitioner (CLion + CMake)";

  inputs = {
    nixpkgs.url = "github:NixOS/nixpkgs/nixos-26.05";
    flake-utils.url = "github:numtide/flake-utils";
  };

  outputs = { self, nixpkgs, flake-utils }:
    flake-utils.lib.eachDefaultSystem (system:
      let
        pkgs = import nixpkgs { inherit system; };

        stdenv = pkgs.stdenv;

        rPackages = with pkgs.rPackages; [
          # Core data manipulation and visualization
          ggplot2
          dplyr
          janitor
          ggthemes
          scales
          svglite
          ggforce
          tidyverse
          ggpattern
          ggbreak
          paletteer
          
          # Database connectivity
          DBI
          RPostgres
          
          # Environment and utility packages
          dotenv
          readr
          # fast csv read
          data_table
          #fast ggsave
          ragg
          
          # Color palettes and themes
          Polychrome
          viridis
          RColorBrewer
          
          # Additional useful packages for data analysis
          tidyr
          stringr
          lubridate
          zoo # ribbon rolling mean

          # Session
          jsonlite
          languageserver

          showtext

          cowplot
          patchwork

          tikzDevice


          kableExtra # latex tables
        ];
        
        # R with required packages
        R-with-packages = pkgs.rWrapper.override {
          packages = rPackages;
        };

      in
      {
        devShells.default = pkgs.mkShell {
          name = "mt-kahypar-dev";

          nativeBuildInputs = with pkgs; [
            cmake
            ninja
            pkg-config
            gdb
            ccache
            clang-tools 
            boost
            # tbb_2022_0
            tbb
            linuxPackages_latest.perf
            samply
          ];

          buildInputs = with pkgs; [
            R-with-packages
            texliveFull # Needed for tikzDevice export of R plots to LaTeX
            boost
            # tbb_2022_0
            tbb
            zlib
            fmt
            hwloc
            python3
            lld
            (pkgs.python3.withPackages (python-pkgs: with python-pkgs; [
              # select Python packages here
              pandas
              jinja2
            ]))
            wget
          ];

          NIX_ENFORCE_NO_NATIVE=false;
          
          shellHook = ''
            export CC=${stdenv.cc}/bin/cc
            export CXX=${stdenv.cc}/bin/c++
            export CMAKE_PREFIX_PATH=${pkgs.tbb.dev}:${pkgs.boost.dev}:$CMAKE_PREFIX_PATH
            export LD_LIBRARY_PATH=${pkgs.boost}/lib:${pkgs.tbb}/lib:$LD_LIBRARY_PATH
            echo "mt-kahypar dev shell ready."
          '';
        };
      });
}
