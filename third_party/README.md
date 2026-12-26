`docs/fasttree.js` is FastTree 2.2.1 by Morgan Price, compiled for the browser with Emscripten from the unmodified `FastTree.c` here.
FastTree is free software under the GNU General Public License, version 2 or later. Source: https://github.com/morgannprice/fasttree

    emcc -O3 -Dmain=ft_run FastTree.c -lm -o fasttree.js --no-entry -sMODULARIZE=1 -sEXPORT_NAME=FastTreeModule \
      -sSINGLE_FILE=1 -sALLOW_MEMORY_GROWTH=1 -sTOTAL_STACK=8MB -sINITIAL_MEMORY=64MB -sFORCE_FILESYSTEM=1 \
      -sEXPORTED_FUNCTIONS=_ft_run,_malloc,_free,_fflush -sEXPORTED_RUNTIME_METHODS=FS,ccall,allocateUTF8,setValue \
      -sENVIRONMENT=worker,web,node
