/* Launch the spectral solver next to this OCRT installation. No shell is used. */
#ifndef _WIN32
#define _XOPEN_SOURCE 700
#endif
#include "rt_inelastic_exec.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <wchar.h>

static const wchar_t *python_runtime(wchar_t *buffer, size_t capacity)
{
    const wchar_t *explicit_path = _wgetenv(L"OCRT_PYTHON");
    if (explicit_path && *explicit_path) return explicit_path;
    const wchar_t *base[] = {_wgetenv(L"CONDA_PREFIX"), _wgetenv(L"USERPROFILE")};
    const wchar_t *suffix[] = {L"\\python.exe", L"\\anaconda3\\python.exe"};
    for (int i = 0; i < 2; i++) {
        if (!base[i] || wcslen(base[i]) + wcslen(suffix[i]) >= capacity) continue;
        swprintf(buffer, capacity, L"%ls%ls", base[i], suffix[i]);
        if (GetFileAttributesW(buffer) != INVALID_FILE_ATTRIBUTES) return buffer;
    }
    return L"python.exe";
}

int rt_inelastic_exec(int argc, char **argv)
{
    (void)argc; (void)argv;
    wchar_t exe[32768], root[32768], python[32768];
    DWORD count = GetModuleFileNameW(NULL, exe, 32768);
    if (!count || count >= 32768) return 2;
    wcscpy(root, exe);
    for (int i = 0; i < 2; i++) {
        wchar_t *slash = wcsrchr(root, L'\\');
        if (!slash) return 2;
        *slash = 0;
    }
    /* Keep the original Unicode argument tail and Windows quoting verbatim. */
    const wchar_t *tail = GetCommandLineW();
    int quoted = 0;
    while (*tail && (quoted || (*tail != L' ' && *tail != L'\t'))) {
        if (*tail == L'"') quoted = !quoted;
        tail++;
    }
    const wchar_t *py = python_runtime(python, 32768);
    size_t n = wcslen(py) + wcslen(root)*2 + wcslen(exe) + wcslen(tail) + 128;
    if (n > 32767) {
        fprintf(stderr,"error: inelastic command exceeds the Windows command line limit\n");
        return 2;
    }
    wchar_t *command = calloc(n,sizeof(*command));
    if (!command) return 2;
    swprintf(command,n,L"\"%ls\" -B -X utf8 \"%ls\\scripts\\run_inelastic.py\" --engine \"%ls\" --root \"%ls\" -- %ls",py,root,exe,root,tail);
    STARTUPINFOW si = {0};
    PROCESS_INFORMATION pi = {0};
    si.cb = sizeof(si);
    si.dwFlags = STARTF_USESTDHANDLES;
    si.hStdInput = GetStdHandle(STD_INPUT_HANDLE);
    si.hStdOutput = GetStdHandle(STD_OUTPUT_HANDLE);
    si.hStdError = GetStdHandle(STD_ERROR_HANDLE);
    BOOL ok = CreateProcessW(NULL,command,NULL,NULL,TRUE,0,NULL,NULL,&si,&pi);
    free(command);
    if (!ok) {
        fprintf(stderr,"error: cannot start inelastic Python runtime (Windows %lu); set OCRT_PYTHON to a Python executable\n",(unsigned long)GetLastError());
        return 2;
    }
    CloseHandle(pi.hThread);
    DWORD status = 2;
    if (WaitForSingleObject(pi.hProcess,INFINITE) == WAIT_OBJECT_0)
        GetExitCodeProcess(pi.hProcess,&status);
    CloseHandle(pi.hProcess);
    return (int)status;
}
#else
#include <limits.h>
#include <unistd.h>
#ifdef __APPLE__
#include <mach-o/dyld.h>
#endif

int rt_inelastic_exec(int argc, char **argv)
{
    char exe[PATH_MAX], path[PATH_MAX];
    const char *origin = argv[0];
#ifdef __linux__
    ssize_t size = readlink("/proc/self/exe",path,sizeof(path)-1);
    if (size > 0 && (size_t)size < sizeof(path)-1) {
        path[size] = 0;
        origin = path;
    }
#elif defined(__APPLE__)
    uint32_t size = sizeof(path);
    if (_NSGetExecutablePath(path,&size) == 0) origin = path;
#endif
    if (!realpath(origin,exe)) { perror("OCRT executable"); return 2; }
    char root[PATH_MAX], script[PATH_MAX];
    strcpy(root,exe);
    for (int i = 0; i < 2; i++) {
        char *slash = strrchr(root,'/');
        if (!slash) return 2;
        *slash = 0;
    }
    if (snprintf(script,sizeof(script),"%s/scripts/run_inelastic.py",root) >= (int)sizeof(script)) return 2;
    const char *py = getenv("OCRT_PYTHON");
    if (!py || !*py) py = "python3";
    char **args = calloc((size_t)argc+12,sizeof(*args));
    if (!args) return 2;
    char *prefix[] = {(char *)py,"-B","-X","utf8",script,"--engine",exe,"--root",root,"--"};
    memcpy(args,prefix,sizeof(prefix));
    memcpy(args+10,argv+1,(size_t)argc*sizeof(*args)); /* includes terminating NULL */
    execvp(py,args);
    perror("cannot start inelastic Python runtime (OCRT_PYTHON)");
    free(args);
    return 2;
}
#endif
