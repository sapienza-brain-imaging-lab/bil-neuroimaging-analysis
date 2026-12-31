classdef GammaFunctions < ni.glm.bf.FourierSet
	methods (Access = protected)
		function this = setColumnNames (this)
			this.column = "Gamma" + (1:this.order);
		end
		
		function bf = getBf (this, dt, ~)
			u			= (0:dt:this.windowLength)';
			bf			= gamma_bf(u, this.order);
		end
	end
end

function bf = gamma_bf(u,h)
	% Return basis functions (Gamma functions) used for Volterra expansion
	% FORMAT bf = spm_gamma_bf(u,h);
	% u   - times {seconds}
	% h   - order
	% bf  - basis functions (mixture of Gammas)
	%__________________________________________________________________________
 
% Karl Friston
% $Id: spm_get_bf.m 4473 2011-09-08 18:07:45Z guillaume $

	u     = u(:);
	bf    = [];
	for i = 2:(1 + h)
		m   = 2^i;
		s   = sqrt(m);
		bf  = [bf spm_Gpdf(u,(m/s)^2,m/s^2)]; %#ok<AGROW>
	end
end
