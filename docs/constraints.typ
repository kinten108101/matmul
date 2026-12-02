To simply demonstrate the methodology in a way that the reader can fit the entire mental model in their head, and also because uploading to the HPCC should only be one source file and other convenience requirements, we define some assumptions about the development environment and coding styles. These are constraining. Thus, the implementation stays minimal throughout development.

_Single source code file_. No $"include"$ except those of the standard libraries when they are needed for debugging. No third party vendored libraries. Reusable code should be manually copy-pasted, thus we are motivated to design them simply.

_Straight-forward build process_. No build system, only use the compile command.

_Types are simple C data-types_. Array elements are floats (e.g. instead of double). Indices are $"int"$ (e.g. instead of $"size_t"$, which depends on stddef.h)

All values are dynamically known. Macro values aren't assumed to be statically known. This impacts

Buffers are heap-allocated.
