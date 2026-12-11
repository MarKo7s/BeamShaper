import numpy as np
from gs import GS

class BeamShaping():

    def __init__(self, gs_engine: GS, slm_efficiency : list[float] = [1.0, 1.0], mtm: np.ndarray | None = None, verbose: bool = True):

        self.verbose = verbose
        #! for the GS
        self.gs = gs_engine
        self.powOutH = 0
        self.powOutV = 0
        self.slm_efficiency = slm_efficiency
        self.slm_attenuation_dB = 0
        self.slm_attenuation_pol = None
        self.slm_launch_eff = 0
        #!end GS

        self._mode = 'MTM' if mtm is not None else 'FREE'

        self._methods = {'transpose': self._invertMTM_transpose,
         'inverse': self._invertMTM_inverse,
          'tiknovov': self._invertMTM_tiknovov}

        self._methods_int = {'transpose': 0, 'inverse': 1, 'tiknovov': 2}

        self._conjugate = False

        self.target_pattern = None
        self.target_pattern_stack = None
        self.input_coeffs = None
        self.input_coeffs_stack = None

        if mtm is not None:
            self.setMTM(mtm)
        else:
            self.mtm = None


    def setInversionMethod(self, method: str | int, damping_dB: float = 4.0):
        if isinstance(method, int):
            method = list(self._methods.keys())[method]
        if method not in self._methods:
            raise ValueError(f"Invalid method: {method}")
        else:
            if self.verbose:
                print(f"Using inversion method: {method}")
            else:
                pass

        self._method = method
        self._method_int = self._methods_int[method]
        self._damping_dB = damping_dB
        self._damping_linear = 1/10**(self._damping_dB / 20)
  

    def setMTM(self, mtm: np.ndarray, inversion_method: str = 'transpose'):
        self.mtm = mtm
        self.mtm = mtm / np.sqrt(np.sum(np.abs(mtm) ** 2))
        self._mode = 'MTM'
        #default by transpose if nothing is set
        self.setInversionMethod(inversion_method)

    def mtmConjugate(self, conjugate : bool = False):
        self._conjugate = conjugate

    def setSLMefficiency(self, slm_efficiency: float):
        """ Efficiency of each arm of the SLM (H and V), 50/50 split beams 1.0 and 1.0 efficiency"""
        self.slm_efficiency = slm_efficiency

    #! Assuming target pattern is norm 
    def setPatternCoeffs(self, target_pattern_coefs_H: np.ndarray, target_pattern_coefs_V: np.ndarray):
        _n = target_pattern_coefs_H.shape[0] * 2
        self.target_pattern = np.zeros(_n, dtype=complex)
        self.target_pattern[::2] = target_pattern_coefs_H
        self.target_pattern[1::2] = target_pattern_coefs_V

        self.target_pattern = self.target_pattern / np.sqrt(np.sum(np.abs(self.target_pattern) ** 2))
        self.target_pattern_stack = np.stack([target_pattern_coefs_H, target_pattern_coefs_V])   # shape (2, n_modes), complex
        self.powInH = sum(abs(target_pattern_coefs_H)**2)
        self.powInV = sum(abs(target_pattern_coefs_V)**2)

        return self.target_pattern_stack


    def getInputCoeffs(self, method : str | int | None = None, conj_mtm: bool = False):
        if isinstance(method, int):
            method = list(self._methods.keys())[method]
        method = method if method is not None else self._method
        if method not in self._methods:
            raise ValueError(f"Invalid method: {method}")
        
        self.input_coeffs = self._methods[method](self.target_pattern, conj_mtm=conj_mtm)
        self.input_coeffs = self.input_coeffs / np.sqrt(np.sum(np.abs(self.input_coeffs) ** 2))

        self.input_coeffs_stack = np.stack([self.input_coeffs[::2], self.input_coeffs[1::2]])   # shape (2, n_modes), complex
        #When backprogating coeffs the split power radio could be different. This is used to calculate the power out of each arm of the SLM.
        #Which is compounded by the mask efficiency, slm efficiency and encapsulated on the attenuation needed on the slm arms.
        self.powOutH = sum(abs(self.input_coeffs_stack[0])**2)
        self.powOutV = sum(abs(self.input_coeffs_stack[1])**2)

        return self.input_coeffs_stack

    def run(self):
        """ Find the masks and the attenuation for the SLM arms to match the target pattern.
        If MTM was set, means that the target patterns are the desired output coefficients (distal side) hence it will return the proximal side masks.
        
        returns: masks[0], masks[1], slm_attenuation_dB, slm_attenuation_pol, slm_launch_eff
        slm_attenuation_dB: dB to scatter on one SLM arm so the delivered H/V ratio matches the target.
        slm_attenuation_pol: 'H' or 'V'
        slm_launch_eff: launch efficiency of the SLM arms"""

        if self._mode == 'MTM':
            coefs = self.getInputCoeffs(conj_mtm=self._conjugate)
            self.gs.run(coefs, verbose = self.verbose)
        else:
            # FREE: coeffs are already proximal (e.g. multi-MTM A_f eigenvector) — skip MTM invert
            if self.target_pattern is None:
                raise ValueError("Target pattern is not set")

            self.powOutH = sum(abs(self.target_pattern[::2])**2)
            self.powOutV = sum(abs(self.target_pattern[1::2])**2)
            # GS expects (2, n_modes) H/V stack, same as MTM path
            self.input_coeffs_stack = np.stack(
                [self.target_pattern[::2], self.target_pattern[1::2]]
            )
            self.gs.run(self.input_coeffs_stack, verbose=self.verbose) 

        masks = self.gs.phase_masks
        masks_eff = self.gs.efficiency
        #wORK OUT ATTENUATION FOR EACH SLM ARM
        self.slm_attenuation_dB, self.slm_attenuation_pol, self.slm_launch_eff = self.slm_attenuation(masks_eff[0], masks_eff[1],
         self.powOutH, self.powOutV, self.slm_efficiency[0], self.slm_efficiency[1])

        

        return masks[0], masks[1], self.slm_attenuation_dB, self.slm_attenuation_pol, self.slm_launch_eff



    def _invertMTM_transpose(self, c, conj_mtm: bool = False):
        if conj_mtm:   
            A = self.mtm.T.conj()
        else:
            A = self.mtm.T
        self.input_coeffs = c @ A

        return self.input_coeffs

    def _invertMTM_inverse(self, c, conj_mtm: bool = False):
        """ Conjugate is relative to the transpose of the MTM, so for compatibility with the transpose method, if conjugate is True, it will conjugate the MTM.T"""
        if conj_mtm == False:   
            A = self.mtm.T.conj()
        else:
            A = self.mtm.T
        self.input_coeffs = np.linalg.lstsq(A, c, rcond=self._damping_linear)[0]

        return self.input_coeffs

    def _invertMTM_tiknovov(self, c, conj_mtm: bool = False):
        """ Conjugate is relative to the transpose of the MTM, so for compatibility with the transpose method, if conjugate is True, it will conjugate the MTM.T """
        if conj_mtm == False:
            A = self.mtm.T.conj()
        else:
            A = self.mtm.T

        self.input_coeffs = self._tiknovov(A, c, self._damping_linear)

        return self.input_coeffs

    #! Static methods

    @staticmethod
    def slm_attenuation(gs_eff_H, gs_eff_V, power_H, power_V, slm_eff_H=1.0, slm_eff_V=1.0):

        available_H = slm_eff_H * gs_eff_H
        available_V = slm_eff_V * gs_eff_V
        balance = (power_H / available_H) / (power_V / available_V)
        balance_db = 10 * np.log10(balance)

        #Target is 1/2 each, so multiply by the efficiency (more power then > 1, less power then < 1) then multiply by the mask efficiency
        pow_arm_h_out = 1/2 * 1/slm_eff_H * gs_eff_H
        pow_arm_v_out = 1/2 * 1/slm_eff_V * gs_eff_V

        if balance_db < 0: #Cut H
            launch_eff = pow_arm_h_out * balance + pow_arm_v_out 
            print(f'Launch efficiency: {launch_eff:0.3f}')
            return abs(balance_db), "H", launch_eff
        else: #Cut V
            launch_eff = pow_arm_h_out + pow_arm_v_out / balance 
            print(f'Launch efficiency: {launch_eff:0.3f}')
            return abs(balance_db), "V", launch_eff

    @staticmethod
    def _tiknovov(A, c, sigma: float):
        u, s, vh = np.linalg.svd(A, full_matrices=False)
        lam = sigma * s[0]
        s_inv = s / (s**2 + lam**2)
        cc = vh.conj().T @ (s_inv * (u.conj().T @ c)) 

        return cc