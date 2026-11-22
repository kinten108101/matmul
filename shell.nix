{ pkgs ? import <nixpkgs> {} }:

let packages = with pkgs; [ gcc gnumake ]; in

pkgs.mkShell { inherit packages; }
