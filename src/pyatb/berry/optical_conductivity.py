from pyatb import RANK, COMM, SIZE, OUTPUT_PATH, RUNNING_LOG, timer
from pyatb.constants import Ry_to_eV
from pyatb.kpt import kpoint_generator
from pyatb.tb import tb
from pyatb.parallel import op_sum
from pyatb.berry.cuda_response import rank_failure, run_cuda_response

import json
import numpy as np
import os
from pathlib import Path
import shutil
import socket
import time

class Optical_Conductivity:
    def __init__(
        self,
        tb: tb,
        **kwarg
    ):
        if tb.nspin == 2:
            raise ValueError('Optical Conductivity only for nspin = 1 or 4 !')

        self.__backend = os.environ.get("PYATB_BACKEND", "cpu")
        if self.__backend not in ("cpu", "cuda"):
            raise ValueError("PYATB_BACKEND must be cpu or cuda")
        self.__tb = tb
        self.__max_kpoint_num = tb.max_kpoint_num
        self.__tb_solver = tb.tb_solver
        self.nspin = tb.nspin

        output_path = os.path.join(OUTPUT_PATH, 'Optical_Conductivity')
        if RANK == 0 and self.__backend == "cpu":
            path_exists = os.path.exists(output_path)
            if path_exists:
                shutil.rmtree(output_path)
                os.mkdir(output_path)
            else:
                os.mkdir(output_path)

        self.output_path = output_path

        if RANK == 0:
            with open(RUNNING_LOG, 'a') as f:
                f.write('\n')
                f.write('\n------------------------------------------------------')
                f.write('\n|                                                    |')
                f.write('\n|               Optical Conductivity                 |')
                f.write('\n|                                                    |')
                f.write('\n------------------------------------------------------')
                f.write('\n\n')

    def set_parameters(self, occ_band, omega, domega, eta, grid, method, static_dielectric_only, use_fermi=False, fermi_energy=0.0, **kwarg):
        start, end = omega[0], omega[1]
        omega_num = int((end - start) / domega) + 1
        k_start = np.zeros(3)
        k_vect1, k_vect2, k_vect3 = np.eye(3)
        k_generator = kpoint_generator.mp_generator(
            self.__max_kpoint_num, k_start, k_vect1, k_vect2, k_vect3, grid)

        self.__occ_band = occ_band
        self.__use_fermi = use_fermi
        self.__fermi_energy = fermi_energy
        self.__start_omega, self.__end_omega = start, end
        self.__domega = domega
        self.__omega_num = omega_num
        self.__eta = eta
        self.__method = method
        self.__static_dielectric_only = static_dielectric_only
        self.__grid = k_generator.grid
        self.__k_generator = k_generator

        if RANK == 0:
            with open(RUNNING_LOG, 'a') as f:
                f.write('\nParameter setting : \n')
                if self.__use_fermi:
                    f.write(' >> fermi_energy                  : %-10.6f\n'%(self.__fermi_energy))
                else:
                    f.write(' >> occ_band                      : %-d\n' % (self.__occ_band))

                if self.__static_dielectric_only:
                    f.write(' >> static_dielectric_only        : %-d\n' % (self.__static_dielectric_only))
                else:
                    f.write(' >> omega                         : %-8.4f %-8.4f\n' % (self.__start_omega, self.__end_omega))
                    f.write(' >> domega                        : %-10.6f\n' % (self.__domega))
                    f.write(' >> eta                           : %-10.6f\n' % (self.__eta))
                    f.write(' >> method                        : %-d\n' % (self.__method))
                

    def print_data(self):
        output_path = self.output_path

        if self.__static_dielectric_only:
            with open(os.path.join(output_path, 'static_dielectric_function.dat'), 'w') as f:
                f.write("%1s%14s%15s%15s%15s%15s%15s%15s%15s%15s\n"
                        %('#', 'xx', 'xy', 'xz', 'yx', 
                        'yy', 'yz', 'zx', 'zy', 'zz'))
                for direction in range(9):
                    f.write("%15.6e"%(self.static_epsilon[direction]))
                f.write('\n')
        else:
            with open(os.path.join(output_path, 'optical_conductivity_real_part.dat'), 'w') as f:
                f.write("%1s%10s%14s%15s%15s%15s%15s%15s%15s%15s%15s%16s\n"
                        %('#', 'omega(eV)', 'xx', 'xy', 'xz', 'yx', 
                        'yy', 'yz', 'zx', 'zy', 'zz', '(Siemens/meter)'))
                for i_omega in range(self.__omega_num):
                    f.write("%10.5f"%(self.__start_omega + self.__domega * i_omega))
                    for direction in range(9):
                        f.write("%15.6e"%(self.optical_conductivity[direction, i_omega].real))
                    f.write('\n')

            with open(os.path.join(output_path, 'optical_conductivity_imag_part.dat'), 'w') as f:
                f.write("%1s%10s%14s%15s%15s%15s%15s%15s%15s%15s%15s%16s\n"
                        %('#', 'omega(eV)', 'xx', 'xy', 'xz', 'yx', 
                        'yy', 'yz', 'zx', 'zy', 'zz', '(Siemens/meter)'))
                for i_omega in range(self.__omega_num):
                    f.write("%10.5f"%((self.__start_omega + self.__domega * i_omega)))
                    for direction in range(9):
                        f.write("%15.6e"%(self.optical_conductivity[direction, i_omega].imag))
                    f.write('\n')

            with open(os.path.join(output_path, 'dielectric_function_real_part.dat'), 'w') as f:
                f.write("%1s%10s%14s%15s%15s%15s%15s%15s%15s%15s%15s\n"
                        %('#', 'omega(eV)', 'xx', 'xy', 'xz', 'yx', 
                        'yy', 'yz', 'zx', 'zy', 'zz'))
                for i_omega in range(self.__omega_num):
                    f.write("%10.5f"%(self.__start_omega + self.__domega * i_omega))
                    for direction in range(9):
                        f.write("%15.6e"%(self.dielectric_function[direction, i_omega].real))
                    f.write('\n')

            with open(os.path.join(output_path, 'dielectric_function_imag_part.dat'), 'w') as f:
                f.write("%1s%10s%14s%15s%15s%15s%15s%15s%15s%15s%15s\n"
                        %('#', 'omega(eV)', 'xx', 'xy', 'xz', 'yx', 
                        'yy', 'yz', 'zx', 'zy', 'zz'))
                for i_omega in range(self.__omega_num):
                    f.write("%10.5f"%((self.__start_omega + self.__domega * i_omega)))
                    for direction in range(9):
                        f.write("%15.6e"%(self.dielectric_function[direction, i_omega].imag))
                    f.write('\n')

    def __agree_response(self, static_only):
        if SIZE == 1:
            return
        # Both backends enter the same collective before their schedules diverge.
        request = (self.__backend, self.__grid, self.__max_kpoint_num, static_only,
                   self.nspin, self.__start_omega, self.__domega, self.__omega_num,
                   self.__eta, self.__method, self.__occ_band, self.__use_fermi,
                   self.__fermi_energy if self.__use_fermi else None)
        if any(other != request for other in COMM.allgather(request)):
            exc = ValueError("optical MPI ranks disagree on backend, grid or response parameters")
            rank_failure(COMM, RANK, SIZE, "response selection", exc)
            raise exc

    def get_optical_conductivity(self):
        self.__agree_response(static_only=False)
        k_generator = self.__k_generator
        if self.__backend == "cuda":
            return self.__cuda_response(k_generator, static_only=False)
        COMM.Barrier()
        if RANK == 0:
            with open(RUNNING_LOG, 'a') as f:
                f.write('\nEnter the optical_conductivity calculation module ==> \n')

        total_kpoint_num = k_generator.total_kpoint_num
        diagnostic = self.__new_diagnostic(total_kpoint_num)
        if diagnostic is not None:
            diagnostic["k_index_intervals"] = []
        self.optical_conductivity = np.zeros([9, self.__omega_num], dtype=complex)
        self.dielectric_function = np.zeros([9, self.__omega_num], dtype=complex)
        offset = 0
        for ik in k_generator:
            COMM.Barrier()
            time_start = time.time()

            ik_process = kpoint_generator.kpoints_in_different_process(SIZE, RANK, ik)
            kpoint_num = ik_process.k_direct_coor_local.shape[0]

            if kpoint_num:
                if diagnostic is not None:
                    started = time.perf_counter()
                try:
                    optical_conductivity_value, dielectric_function_value = self.__tb_solver.get_optical_conductivity(
                        self.nspin, self.__omega_num, self.__domega, self.__start_omega,
                        self.__eta, self.__occ_band, ik_process.k_direct_coor_local,
                        total_kpoint_num, self.__method, self.__use_fermi, self.__fermi_energy
                    )
                except Exception as exc:
                    first = offset + ik_process.ik_start_index
                    rank_failure(COMM, RANK, SIZE, f"CPU k_indices=[{first},{first + kpoint_num})", exc)
                    raise
                if diagnostic is not None:
                    first = offset + ik_process.ik_start_index
                    diagnostic["local_kpoints"] += kpoint_num
                    diagnostic["k_index_intervals"].append([first, first + kpoint_num])
                    diagnostic["seconds"]["cpu_native_evaluation"] += time.perf_counter() - started

                self.optical_conductivity += optical_conductivity_value
                self.dielectric_function += dielectric_function_value

            offset += len(ik)
            COMM.Barrier()
            time_end = time.time()
            if RANK == 0:
                with open(RUNNING_LOG, 'a') as f:
                    if self.nspin == 2:
                        k_factor = 2
                    else:
                        k_factor = 1
                    f.write(' >> Calculated %10d k points, took %.6e s\n'%(ik.shape[0]*k_factor, time_end-time_start))

        if diagnostic is not None:
            started = time.perf_counter()
        self.optical_conductivity = COMM.reduce(self.optical_conductivity, op=op_sum, root=0)
        self.dielectric_function = COMM.reduce(self.dielectric_function, op=op_sum, root=0)

        if diagnostic is not None:
            diagnostic["seconds"]["mpi_reduce"] = time.perf_counter() - started
        self.__finalize_response(diagnostic, static_only=False)
        COMM.Barrier()

        if RANK == 0:
            return self.optical_conductivity, self.dielectric_function
        else:
            return None
        
    def get_static_dielectric_function(self):
        self.__agree_response(static_only=True)
        if self.__backend == "cuda":
            return self.__cuda_response(self.__k_generator, static_only=True)
        COMM.Barrier()
        if RANK == 0:
            with open(RUNNING_LOG, 'a') as f:
                f.write('\nEnter the optical_conductivity calculation module ==> \n')

        k_generator = self.__k_generator
        total_kpoint_num = k_generator.total_kpoint_num
        diagnostic = self.__new_diagnostic(total_kpoint_num)
        self.static_epsilon = np.zeros(9, dtype=float)

        offset = 0
        for ik in k_generator:
            COMM.Barrier()
            time_start = time.time()

            ik_process = kpoint_generator.kpoints_in_different_process(SIZE, RANK, ik)
            kpoint_num = ik_process.k_direct_coor_local.shape[0]

            if kpoint_num:
                if diagnostic is not None:
                    started = time.perf_counter()
                try:
                    temp_static_epsilon = self.__tb_solver.get_static_dielectric_function(
                        self.nspin, self.__occ_band, ik_process.k_direct_coor_local,
                        total_kpoint_num, self.__use_fermi, self.__fermi_energy
                    )
                except Exception as exc:
                    first = offset + ik_process.ik_start_index
                    rank_failure(COMM, RANK, SIZE, f"CPU static k_indices=[{first},{first + kpoint_num})", exc)
                    raise
                if diagnostic is not None:
                    diagnostic["local_kpoints"] += kpoint_num
                    diagnostic["seconds"]["cpu_native_evaluation"] += time.perf_counter() - started

                self.static_epsilon += temp_static_epsilon

            offset += len(ik)
            COMM.Barrier()
            time_end = time.time()
            if RANK == 0:
                with open(RUNNING_LOG, 'a') as f:
                    if self.nspin == 2:
                        k_factor = 2
                    else:
                        k_factor = 1
                    f.write(' >> Calculated %10d k points, took %.6e s\n'%(ik.shape[0]*k_factor, time_end-time_start))

        if diagnostic is not None:
            started = time.perf_counter()
        self.static_epsilon = COMM.reduce(self.static_epsilon, op=op_sum, root=0)

        if diagnostic is not None:
            diagnostic["seconds"]["mpi_reduce"] = time.perf_counter() - started
        self.__finalize_response(diagnostic, static_only=True)
        COMM.Barrier()

        if RANK == 0:
            return self.static_epsilon
        else:
            return None

    def __cuda_response(self, k_generator, static_only):
        diagnostic = self.__new_diagnostic(k_generator.total_kpoint_num)

        def log_selection(device, uuid, implementation, k_lanes):
            with open(RUNNING_LOG, "a") as log:
                log.write(f" >> optical cuda device           : {device} {uuid}\n")
                log.write(f" >> optical cuda response implementation : {implementation}\n")
                log.write(f" >> optical cuda k lanes : {k_lanes}\n")

        result = run_cuda_response(
            self.__tb_solver.tb_solver, COMM, op_sum, RANK, SIZE, k_generator,
            nspin=self.nspin, occupied=self.__occ_band, use_fermi=self.__use_fermi,
            method=self.__method, omega_num=self.__omega_num, start=self.__start_omega,
            domega=self.__domega, eta=self.__eta, static_only=static_only,
            log_selection=log_selection, diagnostic=diagnostic,
        )
        try:
            if RANK == 0:
                with open(RUNNING_LOG, "a") as log:
                    log.write("\n >> optical backend               : cuda\n")
                    log.write(f" >> Calculated {int(k_generator.total_kpoint_num):10d} k points "
                              "using device-resident optical response\n")
                if static_only:
                    self.static_epsilon = result
                else:
                    self.optical_conductivity, self.dielectric_function = result
        except Exception as exc:
            rank_failure(COMM, RANK, SIZE, "output finalization", exc)
            raise
        self.__finalize_response(diagnostic, static_only=static_only)
        if RANK == 0:
            if static_only:
                return self.static_epsilon
            return self.optical_conductivity, self.dielectric_function
        return None

    def __new_diagnostic(self, total_kpoints):
        if not os.environ.get("PYATB_OPTICAL_DIAGNOSTICS_DIR"):
            return None
        seconds = {"cpu_native_evaluation": 0.0} if self.__backend == "cpu" else {}
        diagnostic = {
            "backend": self.__backend,
            "rank": RANK, "size": SIZE, "host": socket.gethostname(), "pid": os.getpid(),
            "local_kpoints": 0, "total_kpoints": int(total_kpoints), "seconds": seconds,
        }

        return diagnostic

    def __save_diagnostic(self, diagnostic):
        if diagnostic is not None:
            directory = Path(os.environ["PYATB_OPTICAL_DIAGNOSTICS_DIR"])
            with (directory / f"optical-rank-{RANK:05d}.json").open("x", encoding="utf-8") as file:
                json.dump(diagnostic, file, indent=2, allow_nan=False)
                file.write("\n")

    def __finalize_response(self, diagnostic, *, static_only):
        try:
            if RANK == 0:
                self.__publish_response(diagnostic, static_only=static_only)
            self.__save_diagnostic(diagnostic)
        except Exception as exc:
            rank_failure(COMM, RANK, SIZE, "output finalization", exc)
            raise

    def __publish_response(self, diagnostic, *, static_only):
        epsilon = self.static_epsilon if static_only else self.dielectric_function
        fp64_path = os.environ.get("PYATB_FP64_OUTPUT_PATH")
        if fp64_path is not None and Path(fp64_path).suffix != ".npz":
            raise ValueError(f"PYATB_FP64_OUTPUT_PATH requires a .npz file, got {fp64_path!r}")
        verify_finite = self.__backend == "cuda" or fp64_path
        if verify_finite and not np.isfinite(epsilon).all():
            quantity = "static_chi" if static_only else "chi"
            raise RuntimeError(f"Optical reduced {quantity} contains nonfinite values")
        if verify_finite and not static_only and not np.isfinite(self.optical_conductivity).all():
            raise RuntimeError("Optical reduced sigma contains nonfinite values")

        if self.__backend == "cuda":
            if os.path.lexists(self.output_path):
                raise FileExistsError(f"CUDA optical output directory already exists: {self.output_path}")
            if fp64_path and os.path.lexists(fp64_path):
                raise FileExistsError(f"CUDA optical FP64 output path already exists: {fp64_path}")
            # Reserve the directory only after a finite response is available.
            # The exclusive FP64 open also protects a concurrent writer.
            os.mkdir(self.output_path)

        # Copy chi only for the FP64 artifact, before adding the identity and
        # losing its small diagonal components to floating-point cancellation.
        chi = epsilon.copy() if fp64_path else None
        epsilon[[0, 4, 8]] += 1.0

        if fp64_path:
            started = time.perf_counter()
            metadata = {
                "backend": self.__backend, "nspin": self.nspin,
                "method": self.__method, "static_only": static_only,
            }
            if static_only:
                arrays = {"static_epsilon": epsilon, "static_chi": chi}
            else:
                arrays = {
                    "energy_ev": self.__start_omega + np.arange(self.__omega_num) * self.__domega,
                    "sigma": self.optical_conductivity, "epsilon": epsilon, "chi": chi,
                }
            with Path(fp64_path).open("xb") as file:
                np.savez(file, **metadata, **arrays)
            if diagnostic is not None:
                diagnostic["seconds"]["fp64_dump"] = time.perf_counter() - started

        if diagnostic is not None:
            started = time.perf_counter()
        self.print_data()
        if diagnostic is not None:
            diagnostic["seconds"]["native_text_output"] = time.perf_counter() - started

    def print_plot_script(self):
        output_path = self.output_path
        script_path = os.path.join(output_path, 'plot_optical.py')
        with open(script_path, 'w') as f:
            plot_script = f"""
import os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

# work_path = '{output_path}'
work_path = os.getcwd()

# constants
direction = {{
    'xx' : 1,
    'xy' : 2,
    'xz' : 3,
    'yx' : 4,
    'yy' : 5,
    'yz' : 6,
    'zx' : 7,
    'zy' : 8,
    'zz' : 9
}}

# Optical conductivity data and dielectric function data
oc_real_part = np.loadtxt(os.path.join(work_path, 'optical_conductivity_real_part.dat'))
oc_imag_part = np.loadtxt(os.path.join(work_path, 'optical_conductivity_imag_part.dat'))
df_real_part = np.loadtxt(os.path.join(work_path, 'dielectric_function_real_part.dat'))
df_imag_part = np.loadtxt(os.path.join(work_path, 'dielectric_function_imag_part.dat'))

# plot
mysize=10
# mpl.rcParams['font.family'] = 'sans-serif'
# mpl.rcParams['font.sans-serif'] = 'Arial'
mpl.rcParams['font.size'] = mysize

def set_fig(fig, ax, bwidth=1.0, width=1, mysize=10):
    ax.spines['top'].set_linewidth(bwidth)
    ax.spines['right'].set_linewidth(bwidth)
    ax.spines['left'].set_linewidth(bwidth)
    ax.spines['bottom'].set_linewidth(bwidth)
    ax.tick_params(length=5, width=width, labelsize=mysize)

x = oc_real_part[:, 0]

for key, value in direction.items():
    fig, ax = plt.subplots(1, 1, tight_layout=True)
    set_fig(fig, ax)

    real = oc_real_part[:, value]
    imag = oc_imag_part[:, value]
    ax.plot(x, real, label='real part', color='b', linewidth=1, linestyle='-')
    ax.plot(x, imag, label='imag part', color='r', linewidth=1, linestyle='-')

    ax.set_title('Optical conductivity', fontsize=12)
    ax.set_xlim(x[0], x[-1])
    ax.set_xlabel(r'$\\hbar \\omega$ (eV)', fontsize=12)
    ax.set_ylabel(r'$\\sigma_{{%s}}$ (S/m)'%(key), fontsize=12)
    ax.legend()

    plt.savefig(os.path.join(work_path, 'oc-%s.pdf'%(key)))
    plt.close('all')

for key, value in direction.items():
    fig, ax = plt.subplots(1, 1, tight_layout=True)
    set_fig(fig, ax)

    real = df_real_part[:, value]
    imag = df_imag_part[:, value]
    ax.plot(x, real, label='real part', color='b', linewidth=1, linestyle='-')
    ax.plot(x, imag, label='imag part', color='r', linewidth=1, linestyle='-')

    ax.set_title('Dielectric function', fontsize=12)
    ax.set_xlim(x[0], x[-1])
    ax.set_xlabel(r'$\\hbar \\omega$ (eV)', fontsize=12)
    ax.set_ylabel(r'$\\epsilon_{{%s}}$'%(key), fontsize=12)
    ax.legend()

    plt.savefig(os.path.join(work_path, 'df-%s.pdf'%(key)))
    plt.close('all')

"""
            f.write(plot_script)

        try:
            import subprocess
            import sys
            script_directory = os.path.dirname(script_path)
            result = subprocess.run([sys.executable, script_path], cwd=script_directory, capture_output=True, text=True)
        except ImportError:
            print('ImportError: Optical conductivity Plot requires matplotlib package!')
            return None
            
        script_path = os.path.join(output_path, 'plot_absorption.py')
        with open(script_path, 'w') as f:
            plot_script = f"""
import os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

# work_path = '{output_path}'
work_path = os.getcwd()

# constants
c = 299792458
hbar = 1.05457182e-34
eV = 1.60217662e-19

direction = {{
    'xx' : 1,
    'xy' : 2,
    'xz' : 3,
    'yx' : 4,
    'yy' : 5,
    'yz' : 6,
    'zx' : 7,
    'zy' : 8,
    'zz' : 9
}}

# Dielectric function data
dielec_r = np.loadtxt(os.path.join(work_path, 'dielectric_function_real_part.dat'))
dielec_i = np.loadtxt(os.path.join(work_path, 'dielectric_function_imag_part.dat'))

need_plot = ["xx", "yy", "zz"]

# plot
mysize=10
# mpl.rcParams['font.family'] = 'sans-serif'
# mpl.rcParams['font.sans-serif'] = 'Arial'
mpl.rcParams['font.size'] = mysize

def set_fig(fig, ax, bwidth=1.0, width=1, mysize=10):
    ax.spines['top'].set_linewidth(bwidth)
    ax.spines['right'].set_linewidth(bwidth)
    ax.spines['left'].set_linewidth(bwidth)
    ax.spines['bottom'].set_linewidth(bwidth)
    ax.tick_params(length=5, width=width, labelsize=mysize)

fig, ax = plt.subplots(1, 3, figsize=(12, 4), tight_layout=True)
for i in range(3):
    set_fig(fig, ax[i])

for index, i in enumerate(need_plot):
    omega = dielec_r[:, 0] # eV
    dielec_xx_r = dielec_r[:, direction[i]]
    dielec_xx_i = dielec_i[:, direction[i]]

    # unit is cm^{{-1}}
    absorp_xx =  np.sqrt(2) * omega * eV / hbar / c * np.sqrt(np.sqrt(dielec_xx_r**2 + dielec_xx_i**2) - dielec_xx_r) / 100

    ax[index].plot(omega, absorp_xx / 1e5)
    ax[index].set_xlim(omega[0], omega[-1])
    ax[index].set_xlabel(r"$\\hbar \\omega$ (eV)", fontsize=12)
    ax[index].set_ylabel(f'$\\\\alpha^{{{{{{i}}}}}}$' + ' ($\\\\times 10^5$ cm$^{{-1}}$)', fontsize=12)

plt.savefig('absorption.png', dpi=600)

"""
            f.write(plot_script)

        try:
            import subprocess
            import sys
            script_directory = os.path.dirname(script_path)
            result = subprocess.run([sys.executable, script_path], cwd=script_directory, capture_output=True, text=True)
        except ImportError:
            print('ImportError: Absorption Plot requires matplotlib package!')
            return None  

    def calculate_optical_conductivity(self, fermi_energy=0.0, occ_band=-1, **kwarg):
        '''
        calculate optical conductivity using Kubo-Greenwood formula
        '''
        timer.start('optical_conductivity', 'calculate optical conductivity')

        if occ_band == -1:
            use_fermi = True
        else:
            use_fermi = False

        try:
            self.set_parameters(use_fermi=use_fermi, fermi_energy=fermi_energy, occ_band=occ_band, **kwarg)
        except Exception as exc:
            rank_failure(COMM, RANK, SIZE, "request setup", exc)
            raise

        if self.__static_dielectric_only:
            static_epsilon_value = self.get_static_dielectric_function()
        else:
            optical_conductivity_value = self.get_optical_conductivity()

        timer.end('optical_conductivity', 'calculate optical conductivity')
        if self.__backend == "cpu":
            COMM.Barrier()

        if RANK == 0:
            if self.__static_dielectric_only:
                return static_epsilon_value
            else:
                return optical_conductivity_value
    
