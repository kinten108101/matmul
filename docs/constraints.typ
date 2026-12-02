To simply demonstrate the methodology in a way that the reader can fit the entire mental model in their head, and also because uploading to the HPCC should only be one source file and other convenience requirements, we define some assumptions about the development environment and coding styles. These are constraining. Thus, the implementation stays minimal throughout development.

_Single source code file_. No $"include"$ except those of the standard libraries when they are needed for debugging. No third party vendored libraries.
