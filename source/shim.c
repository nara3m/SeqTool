#include <stdlib.h>
int tool_main(int, char **);
__attribute__((used)) int run_tool(int c, char **v) { exit(tool_main(c, v)); }
