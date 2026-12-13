// ============================================================================
// Terminal look: colors, the logo, section rules and a progress bar.
// Colors and Unicode are used only when stdout is a terminal that supports
// them and NO_COLOR is not set; otherwise everything prints as plain ASCII
// (so piped output and log files stay clean).
// ============================================================================
#pragma once
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#ifdef _WIN32
#include <io.h>
extern "C" {
__declspec(dllimport) void* __stdcall GetStdHandle(unsigned long);
__declspec(dllimport) int __stdcall GetConsoleMode(void*, unsigned long*);
__declspec(dllimport) int __stdcall SetConsoleMode(void*, unsigned long);
__declspec(dllimport) int __stdcall SetConsoleOutputCP(unsigned);
}
#else
#include <unistd.h>
#endif

namespace ui {
inline bool& fancy() { static bool on = false; return on; }

inline void init() {
  if (getenv("NO_COLOR")) return;
#ifdef _WIN32
  if (!_isatty(_fileno(stdout))) return;
  void* h = GetStdHandle((unsigned long)-11);   // STD_OUTPUT_HANDLE
  unsigned long m = 0;
  if (!GetConsoleMode(h, &m) || !SetConsoleMode(h, m | 0x0004)) return;   // ENABLE_VIRTUAL_TERMINAL_PROCESSING
  SetConsoleOutputCP(65001);   // UTF-8
#else
  if (!isatty(1)) return;
  const char* t = getenv("TERM"); if (!t || !strcmp(t, "dumb")) return;
#endif
  fancy() = true;
}

// styles: empty strings in plain mode
inline const char* S(const char* code) { return fancy() ? code : ""; }
inline const char* rst() { return S("\033[0m"); }
inline const char* bold() { return S("\033[1m"); }
inline const char* gray() { return S("\033[90m"); }
inline const char* cyan() { return S("\033[96m"); }
inline const char* yellow() { return S("\033[93m"); }
inline const char* green() { return S("\033[92m"); }
inline const char* red() { return S("\033[91m"); }
inline const char* magenta() { return S("\033[95m"); }
inline const char* eol() { return S("\033[K"); }   // clear the rest of the line
inline const char* bang() { return fancy() ? "\033[91m!\033[0m" : "!"; }
inline const char* dot() { return fancy() ? "\033[96m\xE2\x80\xA2\033[0m" : "-"; }   // bullet
inline std::string prompt(const std::string& text) {   // "  » text"
  return fancy() ? "  \033[95m\xC2\xBB\033[0m " + text : "  " + text;
}

// logo gradient: cyan -> blue -> violet across the columns
inline void grad(double t, int& r, int& g, int& b) {
  const int c[3][3] = { { 0, 225, 255 }, { 80, 140, 255 }, { 190, 90, 255 } };
  const int k = t < 0.5 ? 0 : 1; const double u = t < 0.5 ? t * 2 : t * 2 - 1;
  r = (int)(c[k][0] + u * (c[k + 1][0] - c[k][0])); g = (int)(c[k][1] + u * (c[k + 1][1] - c[k][1])); b = (int)(c[k][2] + u * (c[k + 1][2] - c[k][2]));
}

// "VORTEXLAB" in block letters. Code: # full block, [ ] { } box corners, | and = box lines.
inline void logo(const char* version, const char* buildName, const std::string& device, bool deviceOk) {
  if (!fancy()) {
    printf("\n  ======================================================================\n");
    printf("   VortexLab 3D %s  -  simplified CM1-style vortex model\n", version);
    printf("   Running on: %s\n", device.c_str());
    printf("  ======================================================================\n");
    return;
  }
  static const char* rows[6] = {
    "##]   ##] ######] ######] ########]#######]##]  ##]##]      #####] ######] ",
    "##|   ##|##[===##]##[==##]{==##[==}##[====}{##]##[}##|     ##[==##]##[==##]",
    "##|   ##|##|   ##|######[}   ##|   #####]   {###[} ##|     #######|######[}",
    "{##] ##[}##|   ##|##[==##]   ##|   ##[==}   ##[##] ##|     ##[==##|##[==##]",
    " {####[} {######[}##|  ##|   ##|   #######]##[} ##]#######]##|  ##|######[}",
    "  {===}   {=====} {=}  {=}   {=}   {======}{=}  {=}{======}{=}  {=}{=====} ",
  };
  printf("\n");
  const int w = (int)strlen(rows[0]);
  for (auto row : rows) {
    printf("  ");
    for (int i = 0; row[i]; i++) {
      int r, g, b; grad((double)i / (w - 1), r, g, b);
      const char ch = row[i]; const char* s = " ";
      switch (ch) {
        case '#': s = "\xE2\x96\x88"; break; case '[': s = "\xE2\x95\x94"; break; case ']': s = "\xE2\x95\x97"; break;
        case '{': s = "\xE2\x95\x9A"; break; case '}': s = "\xE2\x95\x9D"; break; case '|': s = "\xE2\x95\x91"; break;
        case '=': s = "\xE2\x95\x90"; break;
      }
      if (ch == '#') printf("\033[38;2;%d;%d;%dm%s", r, g, b, s);
      else if (ch != ' ') printf("\033[38;2;%d;%d;%dm%s", r / 2, g / 2, b / 2, s);   // the shadow, darker
      else printf(" ");
    }
    printf("\033[0m\n");
  }
  printf("  \033[90m3D tornado & vortex model  \xC2\xB7  CM1-style  \xC2\xB7  \033[0m\033[1mv%s\033[0m\033[90m  \xC2\xB7  %s build\033[0m\n", version, buildName);
  printf("  %s\xE2\x97\x8F\033[0m %s\n", deviceOk ? "\033[92m" : "\033[91m", device.c_str());
}

// "  -- Title ------------" (a colored rule in fancy mode)
inline void section(const std::string& title) {
  if (!fancy()) { printf("\n  %s\n", title.c_str()); return; }
  printf("\n  \033[96m\xE2\x94\x80\xE2\x94\x80 \033[1m%s\033[0m \033[96m", title.c_str());
  for (int i = (int)title.size(); i < 70; i++) printf("\xE2\x94\x80");
  printf("\033[0m\n");
}

// a 12-cell bar for fraction f (0..1); the progress row stays under 120 columns
inline std::string bar(double f) {
  if (f < 0) f = 0; if (f > 1) f = 1;
  const int n = 12, full = (int)(f * n + 0.5);
  std::string s;
  if (fancy()) {
    s = "\033[96m"; for (int i = 0; i < full; i++) s += "\xE2\x96\x88";
    s += "\033[90m"; for (int i = full; i < n; i++) s += "\xE2\x96\x91";
    s += "\033[0m";
  } else {
    s = "["; for (int i = 0; i < n; i++) s += i < full ? '#' : '.'; s += "]";
  }
  return s;
}
}  // namespace ui
