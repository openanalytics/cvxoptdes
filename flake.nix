{
  description = "cvxoptdes: Convex Optimal Experiment Design";

  inputs = {
    # include git submodules in the source (requires Nix >= 2.27)
    self.submodules = true;
    nixpkgs.url = "https://channels.nixos.org/nixpkgs-unstable/nixexprs.tar.xz";
  };

  outputs = inputs: let

    rImports = pkgs: with pkgs.rPackages; [
      Matrix
      R6
      reformulas
      cli
      mgcv
      mirai
    ];

    rSuggests = pkgs: with pkgs.rPackages; [
      highs
      knitr
      rmarkdown
    ];

    rDevPackages = pkgs: with pkgs.rPackages; [
      devtools
      checkglobals
      roxygen2
      tictoc
      ggplot2
      rhub
    ];

    devTools = pkgs: with pkgs; [
      R
      autoconf
      automake
      libtool
      pkg-config
      cmake
      pandoc
    ];

    shellHook = ''
      if [ -f flake.nix ]; then
        mkdir -p .nix-r/bin .nix-r/library
        # stable path to R for Positron
        ln -sfn "$(command -v R)" .nix-r/bin/R
        export R_LIBS="$PWD/.nix-r/library"
      fi
    '';

  in
  {
    devShells = builtins.mapAttrs (
      system: pkgs:
      let
        # positron is unfree, so it needs a separate nixpkgs instance
        positron = (import inputs.nixpkgs {
          inherit system;
          config.allowUnfreePredicate = pkg:
            inputs.nixpkgs.lib.getName pkg == "positron-bin";
        }).positron-bin;
      in
      {
        default = pkgs.mkShell {
          name = "cvxoptdes";
          nativeBuildInputs = devTools pkgs ++ [ positron ];
          buildInputs = rImports pkgs ++ rSuggests pkgs ++ rDevPackages pkgs;
          env.OMP_NUM_THREADS = "1";
          inherit shellHook;
        };
      }
    ) inputs.nixpkgs.legacyPackages;

    packages = builtins.mapAttrs (
      system: pkgs: {
        cvxoptdes = pkgs.rPackages.buildRPackage {
          name = "cvxoptdes";
          src = inputs.self;
          nativeBuildInputs = with pkgs; [
            cmake
            pkg-config
          ];
          propagatedBuildInputs = rImports pkgs;
        };
        default = inputs.self.packages.${system}.cvxoptdes;
      }
    ) inputs.nixpkgs.legacyPackages;
  };
}