#include "GMRFLib/GMRFLib.h"

#ifdef _WIN32
#       include <windows.h>
#else
#       include <pwd.h>
#       include <unistd.h>
#endif

#if defined(__linux__)
#       if !defined(_GNU_SOURCE)
#              define _GNU_SOURCE			       // Required for CPU affinity macros
#       endif
#       include <sched.h>
#       include <ftw.h>
#       include <unistd.h>
#endif

int inla_ncpu(void)
{
	static int res = 0;
	if (res > 0) {
		return res;
	}
#if defined(_SC_NPROCESSORS_ONLN)			       /* Linux, Solaris, AIX */
	res = (int) sysconf(_SC_NPROCESSORS_ONLN);
#elif defined(__APPLE__)				       /* MacOSX */
	int count = -1;
	size_t size = sizeof(count);
	sysctlbyname("hw.ncpu", &count, &size, NULL, 0);
	res = count;
#elif defined(_WIN32)
	SYSTEM_INFO SystemInfo;
	GetSystemInfo(&SystemInfo);
	res = SystemInfo.dwNumberOfProcessors;
#else
	res = 0;
#endif
	return res;
}

#if defined(__linux__)
int inla_remove_dir_callback(const char *dirname, const struct stat *UNUSED(sb), int typeflag, struct FTW *UNUSED(ftwbuf))
{
	if (typeflag == FTW_F || typeflag == FTW_SL) {
		unlink(dirname);
	} else if (typeflag == FTW_DP) {
		rmdir(dirname);
	}
	return 0;
}

void inla_remove_dir(char *dirname)
{
	nftw(dirname, inla_remove_dir_callback, 10, FTW_DEPTH | FTW_PHYS);
}
#else
void inla_remove_dir(char *UNUSED(dirname))
{
}
#endif

int inla_mkdir(const char *dirname)
{
#if defined(_WIN32)
	return mkdir(dirname);
#else
	return mkdir(dirname, S_IRWXU | S_IRWXG | S_IROTH | S_IXOTH);
#endif
}

// this is from https://stackoverflow.com/questions/2513505/how-to-get-available-memory-c-g
// return RAM in Mb
#if defined(_WIN32)
unsigned long long getTotalSystemMemory()
{
	MEMORYSTATUSEX status;
	status.dwLength = sizeof(status);
	GlobalMemoryStatusEx(&status);
	return ((status.ullTotalPhys / 1024L / 1024L));
}
#else
unsigned long long getTotalSystemMemory()
{
	long pages = sysconf(_SC_PHYS_PAGES);
	long page_size = sysconf(_SC_PAGE_SIZE);
	return ((pages * page_size) / 1024L / 1024L);
}
#endif

#if defined(_WIN32)

BOOL WINAPI inla_signal_func(DWORD ctrl_type)
{
	if (ctrl_type == CTRL_C_EVENT || ctrl_type == CTRL_CLOSE_EVENT || ctrl_type == CTRL_BREAK_EVENT) {
		GMRFLib_color_reset();
		ExitProcess(EXIT_FAILURE);
		return TRUE;
	}
	return FALSE;
}

#else

void inla_signal_func(int signum)
{
	LOG_INFO("recieve signal %1d [%s]", signum, inla_signal_name(signum));
	switch (signum) {
	case SIGINT:
	case SIGQUIT:
	case SIGTERM:
	case SIGABRT:
		GMRFLib_color_reset();
		_Exit(EXIT_FAILURE);
		break;
	case SIGUSR1:
	case SIGUSR2:
		GMRFLib_write_state = 1;
		LOG_INFO("set GMRFLib_write_state = 1");
		break;
	default:
		break;
	}
}

#endif

const char *inla_signal_name(int signum)
{
#define SIGNUM_MAX 64
	static const char *signal_name[SIGNUM_MAX + 1];
	int first = 1;
	if (first) {
#pragma omp critical (Name_402e8fe639d48275a2d0cf548398de05903335a5)
		if (first) {
			signal_name[0] = NULL;
			signal_name[1] = "SIGHUP";
			signal_name[2] = "SIGINT";
			signal_name[3] = "SIGQUIT";
			signal_name[4] = "SIGILL";
			signal_name[5] = "SIGTRAP";
			signal_name[6] = "SIGABRT";
			signal_name[7] = "SIGBUS";
			signal_name[8] = "SIGFPE";
			signal_name[9] = "SIGKILL";
			signal_name[10] = "SIGUSR1";
			signal_name[11] = "SIGSEGV";
			signal_name[12] = "SIGUSR2";
			signal_name[13] = "SIGPIPE";
			signal_name[14] = "SIGALRM";
			signal_name[15] = "SIGTERM";
			signal_name[16] = "SIGSTKFLT";
			signal_name[17] = "SIGCHLD";
			signal_name[18] = "SIGCONT";
			signal_name[19] = "SIGSTOP";
			signal_name[20] = "SIGTSTP";
			signal_name[21] = "SIGTTIN";
			signal_name[22] = "SIGTTOU";
			signal_name[23] = "SIGURG";
			signal_name[24] = "SIGXCPU";
			signal_name[25] = "SIGXFSZ";
			signal_name[26] = "SIGVTALRM";
			signal_name[27] = "SIGPROF";
			signal_name[28] = "SIGWINCH";
			signal_name[29] = "SIGIO";
			signal_name[30] = "SIGPWR";
			signal_name[31] = "SIGSYS";
			signal_name[34] = "SIGRTMIN";
			signal_name[35] = "SIGRTMIN+1";
			signal_name[36] = "SIGRTMIN+2";
			signal_name[37] = "SIGRTMIN+3";
			signal_name[38] = "SIGRTMIN+4";
			signal_name[39] = "SIGRTMIN+5";
			signal_name[40] = "SIGRTMIN+6";
			signal_name[41] = "SIGRTMIN+7";
			signal_name[42] = "SIGRTMIN+8";
			signal_name[43] = "SIGRTMIN+9";
			signal_name[44] = "SIGRTMIN+10";
			signal_name[45] = "SIGRTMIN+11";
			signal_name[46] = "SIGRTMIN+12";
			signal_name[47] = "SIGRTMIN+13";
			signal_name[48] = "SIGRTMIN+14";
			signal_name[49] = "SIGRTMIN+15";
			signal_name[50] = "SIGRTMAX-14";
			signal_name[51] = "SIGRTMAX-13";
			signal_name[52] = "SIGRTMAX-12";
			signal_name[53] = "SIGRTMAX-11";
			signal_name[54] = "SIGRTMAX-10";
			signal_name[55] = "SIGRTMAX-9";
			signal_name[56] = "SIGRTMAX-8";
			signal_name[57] = "SIGRTMAX-7";
			signal_name[58] = "SIGRTMAX-6";
			signal_name[59] = "SIGRTMAX-5";
			signal_name[60] = "SIGRTMAX-4";
			signal_name[61] = "SIGRTMAX-3";
			signal_name[62] = "SIGRTMAX-2";
			signal_name[63] = "SIGRTMAX-1";
			signal_name[64] = "SIGRTMAX";
			first = 0;
		}
	}

	if (signum >= 1 && signum <= SIGNUM_MAX) {
		return signal_name[signum];
	}
	return NULL;
}

int inla_reset(void)
{
	// reset static variables various places as need need to call _ai_INLA() twice in preopt_mode

	GMRFLib_opt_exit();
	R_rgeneric_cputime = 0.0;
	return GMRFLib_SUCCESS;
}

void inla_at_exit(void)
{
	GMRFLib_color_reset();
}

int inla_endian(void)
{
	int x = 1;
	return ((*(char *) &x) ? INLA_LITTLE_ENDIAN : INLA_BIG_ENDIAN);
}

int inla_parse_libR(inla_tp *mb, dictionary *ini, int sec)
{
	/*
	 * parse section = libR
	 */

	if (mb->verbose) {
		printf("\tinla_parse_libR...\n");
	}
	char *secname = Strdup(iniparser_getsecname(ini, sec));
	if (mb->verbose) {
		printf("\t\tsection[%s]\n", secname);
	}

	char *R_HOME = Strdup(iniparser_getstring(ini, inla_string_join(secname, "R_HOME"), NULL));
	char *INLA_R_HOME = Strdup(getenv("INLA_R_HOME"));

	if (INLA_R_HOME) {
		// overrides the argument set. need this for the remote option
		mb->libR_R_HOME = INLA_R_HOME;
	} else if (R_HOME && (my_dir_exists(R_HOME) == INLA_OK)) {
		mb->libR_R_HOME = R_HOME;
	} else {
		// use environment variable R_HOME if set
		char *env = Strdup(getenv("R_HOME"));
		mb->libR_R_HOME = (env ? env : NULL);
	}

	if (mb->libR_R_HOME) {
		inla_set_R_home(mb->libR_R_HOME);
	}

	if (mb->verbose) {
		if (mb->libR_R_HOME) {
			printf("\t\t\tR_HOME=[%s]\n", mb->libR_R_HOME);
		} else {
			printf("\t\t\tR_HOME=[NULL] (either not set or invalid)\n");
		}
	}

	return INLA_OK;
}

int inla_tolower(char *string)
{
	if (string) {
		for (int i = 0; i < (int) strlen(string); i++) {
			string[i] = (char) tolower((int) string[i]);
		}
	}
	return GMRFLib_SUCCESS;
}

#define NUM_P_CORES_DEFAULT() inla_helper_host_max_threads()

#if defined(__linux__)
#       include <stdio.h>
#       include <stdlib.h>
#       include <unistd.h>
#       include <sys/stat.h>
#       include <sched.h>
#       include <hwloc.h>
// Handles modern Intel & AMD hybrid architectures. hwloc 2.4 added it, and
// RHEL 8 (manylinux_2_28) still ships 2.2, so the header is absent there.
// Ask the compiler whether the header exists; HWLOC_API_VERSION (2.4 is
// 0x00020400) covers the compilers that have no __has_include.
#       if defined(__has_include)
#              if __has_include(<hwloc/cpukinds.h>)
#                     define INLA_HAVE_HWLOC_CPUKINDS 1
#              endif
#       elif HWLOC_API_VERSION >= 0x00020400
#              define INLA_HAVE_HWLOC_CPUKINDS 1
#       endif

#       if defined(INLA_HAVE_HWLOC_CPUKINDS)
#              include <hwloc/cpukinds.h>
#       endif

#       define MAX_CORES (2*1024)
static int *g_p_core_pu_ids = NULL;
static int g_p_core_count = 0;

int inla_num_p_cores(int verbose)
{
	static int res = 0;
	if (res) {
		return res;
	}

	g_p_core_count = 0;
	Free(g_p_core_pu_ids);
	g_p_core_pu_ids = Calloc(MAX_CORES, int);
	hwloc_topology_t topology;
	if (hwloc_topology_init(&topology) < 0)
		return NUM_P_CORES_DEFAULT();

	// Force reading of raw physical hardware topology
	hwloc_topology_set_flags(topology, HWLOC_TOPOLOGY_FLAG_WHOLE_SYSTEM);
	hwloc_topology_load(topology);

	int total_cores = hwloc_get_nbobjs_by_type(topology, HWLOC_OBJ_CORE);
	int num_l2_caches = hwloc_get_nbobjs_by_type(topology, HWLOC_OBJ_L2CACHE);
#       if defined(INLA_HAVE_HWLOC_CPUKINDS)
	int num_kinds = hwloc_cpukinds_get_nr(topology, 0);
#       endif

	// --------------------------------------------------------------------
	// STEP 1: SCAN FOR PHYSICAL CACHE ASYMMETRY (Perfect for ARM/DGX Spark)
	// --------------------------------------------------------------------
	size_t max_l2_size = 0;
	for (int i = 0; i < num_l2_caches; i++) {
		hwloc_obj_t l2_obj = hwloc_get_obj_by_type(topology, HWLOC_OBJ_L2CACHE, i);
		if (l2_obj && l2_obj->attr && l2_obj->attr->cache.size > max_l2_size) {
			max_l2_size = l2_obj->attr->cache.size;
		}
	}

	int is_heterogeneous_cache = 0;
	if (max_l2_size > 0) {
		for (int i = 0; i < num_l2_caches; i++) {
			hwloc_obj_t l2_obj = hwloc_get_obj_by_type(topology, HWLOC_OBJ_L2CACHE, i);
			if (l2_obj && l2_obj->attr && l2_obj->attr->cache.size < max_l2_size) {
				is_heterogeneous_cache = 1;    // Found lower-tier efficiency caches!
				break;
			}
		}
	}

	if (is_heterogeneous_cache) {
		// Isolate all physical cores linked to the highest cache size tier
		for (int i = 0; i < total_cores && g_p_core_count < MAX_CORES; i++) {
			hwloc_obj_t core_obj = hwloc_get_obj_by_type(topology, HWLOC_OBJ_CORE, i);
			if (core_obj) {
				int matches_p_core = 0;
				for (int j = 0; j < num_l2_caches; j++) {
					hwloc_obj_t l2_obj = hwloc_get_obj_by_type(topology, HWLOC_OBJ_L2CACHE, j);
					if (l2_obj && l2_obj->attr && l2_obj->attr->cache.size == max_l2_size) {
						if (hwloc_bitmap_intersects(core_obj->cpuset, l2_obj->cpuset)) {
							matches_p_core = 1;
							break;
						}
					}
				}
				if (matches_p_core) {
					g_p_core_pu_ids[g_p_core_count] = hwloc_bitmap_first(core_obj->cpuset);
					g_p_core_count++;
				}
			}
		}
		if (verbose) {
			printf("[Linux Detected] Hybrid layout found via Cache inspection: %d perf.cores\n", g_p_core_count);
		}
	}
	// --------------------------------------------------------------------
	// STEP 2: FALLBACK TO OS SCHEDULER KINDS (Perfect for Intel/AMD x86)
	// 
	// Compiled out where hwloc has no cpukinds, RHEL 8 being the case that
	// matters. Step 1 still finds hybrid layouts through cache asymmetry and
	// Step 3 handles symmetric machines, so the effect is the same as a CPU
	// reporting a single kind.
	// --------------------------------------------------------------------
#       if defined(INLA_HAVE_HWLOC_CPUKINDS)
	else if (num_kinds > 1) {
		hwloc_bitmap_t p_core_cpuset = hwloc_bitmap_alloc();
		int best_kind_index = num_kinds - 1;
		hwloc_cpukinds_get_info(topology, best_kind_index, p_core_cpuset, NULL, NULL, NULL, 0);
		for (int i = 0; i < total_cores && g_p_core_count < MAX_CORES; i++) {
			hwloc_obj_t core_obj = hwloc_get_obj_by_type(topology, HWLOC_OBJ_CORE, i);
			if (core_obj && hwloc_bitmap_intersects(core_obj->cpuset, p_core_cpuset)) {
				g_p_core_pu_ids[g_p_core_count] = hwloc_bitmap_first(core_obj->cpuset);
				g_p_core_count++;
			}
		}
		hwloc_bitmap_free(p_core_cpuset);
		if (verbose) {
			printf("[Linux Detected] Hybrid layout found from OS scheduler: %d perf.cores\n", g_p_core_count);
		}
	}
#       endif
	// --------------------------------------------------------------------
	// STEP 3: FALLBACK TO STANDARD SYMMETRIC (EPYC Servers / Older CPUs)
	// --------------------------------------------------------------------
	else {
		for (int i = 0; i < total_cores && g_p_core_count < MAX_CORES; i++) {
			hwloc_obj_t core_obj = hwloc_get_obj_by_type(topology, HWLOC_OBJ_CORE, i);
			if (core_obj) {
				g_p_core_pu_ids[g_p_core_count] = hwloc_bitmap_first(core_obj->cpuset);
				g_p_core_count++;
			}
		}
		if (verbose) {
			printf("[Linux Detected] Symmetric architecture found. Using all %d physical cores.\n", g_p_core_count);
		}
	}

	hwloc_topology_destroy(topology);
	if (verbose) {
		printf("Target Logical OS PU IDs for pinning: ");
		for (int i = 0; i < g_p_core_count; i++)
			printf("%1d ", g_p_core_pu_ids[i]);
		printf("\n");
	}

	res = g_p_core_count;
	return g_p_core_count;
}

int inla_lock_to_p_cores(void)
{
	return 0;
}

int inla_lock_thread_to_p_core(int tid, int verbose)
{
	if (g_p_core_count == 0)
		return 0;
	if (LEGAL(tid, g_p_core_count)) {
		int target_pu = g_p_core_pu_ids[tid];
		cpu_set_t mask;
		CPU_ZERO(&mask);
		CPU_SET(target_pu, &mask);
		if (pthread_setaffinity_np(pthread_self(), sizeof(cpu_set_t), &mask) == 0) {
			if (verbose) {
				int actual_pu = sched_getcpu();
				printf("[Thread %d] Fixed to P-Core (PU %d). OS Verification: Active on PU %d\n", tid, target_pu, actual_pu);
			}
			return 0;
		} else {
			perror("Linux pthread_setaffinity_np failed");
			return 1;
		}
	}
	return 0;
}
#endif

#if defined(__APPLE__)
#       include <stdio.h>
#       include <sys/types.h>
#       include <sys/sysctl.h>
#       include <pthread.h>

int inla_num_p_cores(int POSSIBLY_UNUSED(verbose))
{
	static int res = 0;
	if (res > 0) {
		return res;
	}

	// query macOS kernel attributes directly via sysctl
	int64_t p_cores = 0;
	size_t size = sizeof(p_cores);

	if (sysctlbyname("hw.perflevel0.physicalcpu", &p_cores, &size, NULL, 0) != 0) {
		// Fallback to total physical cores if the metric is missing
		int64_t total_cores = 0;
		size_t total_size = sizeof(total_cores);
		sysctlbyname("hw.physicalcpu", &total_cores, &total_size, NULL, 0);
		p_cores = total_cores;
	}
	res = (p_cores > 0 ? p_cores : NUM_P_CORES_DEFAULT());
	return res;
}

int inla_lock_to_p_cores(void)
{
	// lock == 'bind' here
	// Elevate the current thread to the absolute highest performance tier.
	// This strictly forces macOS to run your code on the P-Cores.
	int result = pthread_set_qos_class_self_np(QOS_CLASS_USER_INITIATED, 0);
	if (result != 0) {
		perror("Failed to set Mac QoS class");
		return 1;
	}
	return 0;
}

int inla_lock_thread_to_p_core(int POSSIBLY_UNUSED(tid), int POSSIBLY_UNUSED(verbose))
{
	return 0;
}
#endif

#if defined(_WIN32)
#       include <windows.h>
int inla_lock_to_p_cores(void)
{
	// not yet implemented. very different on Windows, not sure its worth while
	return 0;
}

int inla_lock_thread_to_p_core(int POSSIBLY_UNUSED(tid), int POSSIBLY_UNUSED(verbose))
{
	return 0;
}

int inla_num_p_cores(int verbose)
{
	static int res = 0;
	if (res > 0) {
		return res;
	}
	
	int p_cores_default = NUM_P_CORES_DEFAULT();
	DWORD bufferSize = 0;
	// First call to determine the required buffer size
	if (!GetLogicalProcessorInformationEx(RelationProcessorCore, NULL, &bufferSize)) {
		if (GetLastError() != ERROR_INSUFFICIENT_BUFFER) {
			if (verbose) {
				LOG_ERROR("Error determining buffer size. Code: %lu\n", GetLastError());
			}
			return p_cores_default;
		}
	}

	PSYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX buffer = (PSYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX) malloc(bufferSize);
	Assert(buffer);
	// Second call to actually populate the buffer
	if (!GetLogicalProcessorInformationEx(RelationProcessorCore, buffer, &bufferSize)) {
		LOG_ERROR("Error retrieving processor information. Code: %lu", GetLastError());
		free(buffer);
		return p_cores_default;
	}

	int totalPhysicalCores = 0;
	BYTE maxEfficiency = 0;
	// Step 1: Find the maximum EfficiencyClass value across all cores
	unsigned char *ptr = (unsigned char *) buffer;
	unsigned char *end = ptr + bufferSize;

	while (ptr < end) {
		PSYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX info = (PSYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX) ptr;

		if (info->Relationship == RelationProcessorCore) {
			totalPhysicalCores++;
			if (info->Processor.EfficiencyClass > maxEfficiency) {
				maxEfficiency = info->Processor.EfficiencyClass;
			}
		}
		ptr += info->Size;
	}
	// Step 2: Count how many cores belong to that maximum efficiency class
	int pCoreCount = 0;
	int POSSIBLY_UNUSED(eCoreCount) = 0;
	ptr = (unsigned char *) buffer;
	while (ptr < end) {
		PSYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX info = (PSYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX) ptr;
		if (info->Relationship == RelationProcessorCore) {
			// If the max efficiency is 0, the system is symmetric (all cores are the same)
			if (maxEfficiency == 0) {
				pCoreCount = totalPhysicalCores;
				break;
			} else {
				if (info->Processor.EfficiencyClass == maxEfficiency) {
					pCoreCount++;
				} else {
					eCoreCount++;
				}
			}
		}
		ptr += info->Size;
	}
	free(buffer);

	if (verbose) {
		if (maxEfficiency > 0) {
			printf("Performance Cores (P-Cores): %d\n", pCoreCount);
			printf("Efficiency Cores (E-Cores):  %d\n", eCoreCount);
		} else {
			printf("Performance Cores (P-Cores): %d (Symmetric CPU Architecture)\n", pCoreCount);
			printf("Efficiency Cores (E-Cores):  0\n");
		}
	}
	res = (pCoreCount > 0 ? pCoreCount : NUM_P_CORES_DEFAULT());
	return res;
}
#endif

#if !defined(__linux__) && !defined(__APPLE__) && !defined(_WIN32)
int inla_lock_to_p_cores(void)
{
	return 0;
}

int inla_num_p_cores(int POSSIBLY_UNUSED(verbose))
{
	return 0;
}
#endif
