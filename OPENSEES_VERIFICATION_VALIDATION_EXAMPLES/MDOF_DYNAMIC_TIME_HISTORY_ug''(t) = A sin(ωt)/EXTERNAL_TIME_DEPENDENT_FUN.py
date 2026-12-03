def EXTERNAL_TIME_DEPENDENT_01(Amplitude, omega_DT, DT, DT_time):
    # ug**(t) = A sin(wt)
    import numpy as np
    import matplotlib.pyplot as plt
    # External Acceleration Durations
    num_steps = int(DT_time / DT)
    load_time = np.linspace(0, DT_time, num_steps) 
    target_frequency = 1.0 * omega_DT  # Target excitation frequency
    DT_ACC = Amplitude * np.sin(target_frequency * load_time)
    # Plot External Time-dependent Loading
    plt.figure(figsize=(10, 6))
    plt.plot(load_time, DT_ACC, label=f'External Ground Motion: ug**(t) = A sin(wt) - Max: {np.max(DT_ACC):.3f}', linewidth=5)
    plt.title('External Time-dependent Seismic Ground Motion Over Time')
    plt.xlabel('Time (s)')
    plt.ylabel('ug**(t)')
    plt.grid(True)
    plt.legend()
    plt.show()
    return DT_ACC

#DT_ACC = EXTERNAL_TIME_DEPENDENT_01(Amplitude, omega_DT, DT, DT_time)

def EXTERNAL_TIME_DEPENDENT_02(Amplitude, omega_DT, DT, DT_time):
    # ug**(t) = A exp(-0.05wt)
    import numpy as np
    import matplotlib.pyplot as plt
    # External Acceleration Durations
    num_steps = int(DT_time / DT)
    load_time = np.linspace(0, DT_time, num_steps) 
    target_frequency = 1.0 * omega_DT  # Target excitation frequency
    DT_ACC = Amplitude * np.exp(-0.05*target_frequency * load_time)
    # Plot External Time-dependent Loading
    plt.figure(figsize=(10, 6))
    plt.plot(load_time, DT_ACC, label=f'External Ground Motion: ug**(t) = A exp(-0.05wt) - Max: {np.max(DT_ACC):.3f}', linewidth=5)
    plt.title('External Time-dependent Seismic Ground Motion Over Time')
    plt.xlabel('Time (s)')
    plt.ylabel('ug**(t)')
    plt.grid(True)
    plt.legend()
    plt.show()
    return DT_ACC

#DT_ACC02 = EXTERNAL_TIME_DEPENDENT_02(Amplitude, omega_DT, DT, DT_time)

def EXTERNAL_TIME_DEPENDENT_03(Amplitude, omega_DT, DT, DT_time): # P(t): m . ug**(t)
    # ug**(t) = A exp(-0.05wt) sin(wt)     
    import numpy as np
    import matplotlib.pyplot as plt
    # External Acceleration Durations
    num_steps = int(DT_time / DT)
    load_time = np.linspace(0, DT_time, num_steps) 
    target_frequency = 1.0 * omega_DT  # Target excitation frequency
    DT_ACC = Amplitude * np.exp(-0.05*target_frequency * load_time) * np.sin(target_frequency * load_time)
    # Plot External Time-dependent Loading
    plt.figure(figsize=(10, 6))
    plt.plot(load_time, DT_ACC, label=f'External Ground Motion: ug**(t) = A exp(-0.05wt) sin(wt)  - Max: {np.max(DT_ACC):.3f}', linewidth=5)
    plt.title('External Time-dependent Seismic Ground Motion Over Time')
    plt.xlabel('Time (s)')
    plt.ylabel('ug**(t)')
    plt.grid(True)
    plt.legend()
    plt.show()
    return DT_ACC

#DT_ACC03 = EXTERNAL_TIME_DEPENDENT_03(M, omega_DT, DT, DT_time)

def EXTERNAL_TIME_DEPENDENT_04(Amplitude, omega_DT, DT, DT_time): # P(t): m . ug**(t)
    # ug**(t) = A cos(wt)    
    import numpy as np
    import matplotlib.pyplot as plt
    # External Acceleration Durations
    num_steps = int(DT_time / DT)
    load_time = np.linspace(0, DT_time, num_steps) 
    target_frequency = 1.0 * omega_DT  # Target excitation frequency
    DT_ACC = Amplitude * np.cos(target_frequency * load_time)
    # Plot External Time-dependent Loading
    plt.figure(figsize=(10, 6))
    plt.plot(load_time, DT_ACC, label=f'External Ground Motion: ug**(t) = A cos(wt) - Max: {np.max(DT_ACC):.3f}', linewidth=5)
    plt.title('External Time-dependent Seismic Ground Motion Over Time')
    plt.xlabel('Time (s)')
    plt.ylabel('ug**(t)')
    plt.grid(True)
    plt.legend()
    plt.show()
    return DT_ACC

#DT_ACC04 = EXTERNAL_TIME_DEPENDENT_04(M, omega_DT, DT, DT_time)

def EXTERNAL_TIME_DEPENDENT_05(Amplitude, omega_DT, DT, DT_time): # ug**(t)
    # ug**(t) = A exp(-0.05wt) cos(wt)    
    import numpy as np
    import matplotlib.pyplot as plt
    # External Acceleration Durations
    num_steps = int(DT_time / DT)
    load_time = np.linspace(0, DT_time, num_steps) 
    target_frequency = 1.0 * omega_DT  # Target excitation frequency
    DT_ACC = Amplitude * np.exp(-0.05*target_frequency * load_time) * np.cos(target_frequency * load_time)
    # Plot External Time-dependent Loading
    plt.figure(figsize=(10, 6))
    plt.plot(load_time, DT_ACC, label=f'External Ground Motion: ug**(t) = A exp(-0.05wt) cos(wt)  - Max: {np.max(DT_ACC):.3f}', linewidth=5)
    plt.title('External Time-dependent Seismic Ground Motion Over Time')
    plt.xlabel('Time (s)')
    plt.ylabel('ug**(t)')
    plt.grid(True)
    plt.legend()
    plt.show()
    return DT_ACC

#DT_ACC05 = EXTERNAL_TIME_DEPENDENT_04(M, omega_DT, DT, DT_time)

def EXTERNAL_TIME_DEPENDENT_06(Amplitude, omega_DT, DT, DT_time): # ug**(t)
    # ug**(t) = A exp(-0.05wt) sin(wt) cos(wt)   
    import numpy as np
    import matplotlib.pyplot as plt
    # External Acceleration Durations
    num_steps = int(DT_time / DT)
    load_time = np.linspace(0, DT_time, num_steps) 
    target_frequency = 1.0 * omega_DT  # Target excitation frequency
    DT_ACC = Amplitude * np.exp(-0.05*target_frequency * load_time) * np.sin(target_frequency * load_time) * np.cos(target_frequency * load_time)
    # Plot External Time-dependent Loading
    plt.figure(figsize=(10, 6))
    plt.plot(load_time, DT_ACC, label=f'External Ground Motion: ug**(t) = A exp(-0.05wt) sin(wt) cos(wt) - Max: {np.max(DT_ACC):.3f}', linewidth=5)
    plt.title('External Time-dependent Seismic Ground Motion Over Time')
    plt.xlabel('Time (s)')
    plt.ylabel('ug**(t)')
    plt.grid(True)
    plt.legend()
    plt.show()
    return DT_ACC

#DT_ACC06 = EXTERNAL_TIME_DEPENDENT_04(Amplitude, omega_DT, DT, DT_time)

def EXTERNAL_TIME_DEPENDENT_07(Amplitude, omega_DT, DT, DT_time): # ug**(t)
    # ug**(t) = A exp(+0.05wt) cos(wt)    
    import numpy as np
    import matplotlib.pyplot as plt
    # External Acceleration Durations
    num_steps = int(DT_time / DT)
    load_time = np.linspace(0, DT_time, num_steps) 
    target_frequency = 1.0 * omega_DT  # Target excitation frequency
    DT_ACC = Amplitude * np.exp(+0.05*target_frequency * load_time) * np.cos(target_frequency * load_time)
    # Plot External Time-dependent Loading
    plt.figure(figsize=(10, 6))
    plt.plot(load_time, DT_ACC, label=f'External Ground Motion: ug**(t) = A exp(+0.05wt) cos(wt)  - Max: {np.max(DT_ACC):.3f}', linewidth=5)
    plt.title('External Time-dependent Seismic Ground Motion Over Time')
    plt.xlabel('Time (s)')
    plt.ylabel('ug**(t)')
    plt.grid(True)
    plt.legend()
    plt.show()
    return DT_ACC

#DT_ACC07 = EXTERNAL_TIME_DEPENDENT_07(Amplitude, omega_DT, DT, DT_time)

def EXTERNAL_TIME_DEPENDENT_08(Amplitude, omega_DT, DT, DT_time): # ug**(t)
    # ug**(t) = A exp(+0.05wt) cos(wt)    
    import numpy as np
    import matplotlib.pyplot as plt
    # External Acceleration Durations
    num_steps = int(DT_time / DT)
    load_time = np.linspace(0, DT_time, num_steps) 
    target_frequency_01 = 1.0 * omega_DT  # Target excitation frequency
    target_frequency_02 = 1.0 * omega_DT  # Target excitation frequency
    target_frequency_03 = 1.0 * omega_DT  # Target excitation frequency
    DT_ACC = Amplitude * np.exp(0.05*target_frequency_01 * load_time) * (np.sin(target_frequency_02 * load_time) + np.cos(target_frequency_03 * load_time))
    # Plot External Time-dependent Loading
    plt.figure(figsize=(10, 6))
    plt.plot(load_time, DT_ACC, label=f'External Ground Motion: ug**(t) = A exp(-0.05wt) (sin(wt) + cos(wt))  - Max: {np.max(DT_ACC):.3f}', linewidth=5)
    plt.title('External Time-dependent Seismic Ground Motion Over Time')
    plt.xlabel('Time (s)')
    plt.ylabel('ug**(t)')
    plt.grid(True)
    plt.legend()
    plt.show()
    return DT_ACC

#DT_ACC08 = EXTERNAL_TIME_DEPENDENT_08(Amplitude, omega_DT, DT, DT_time)