classdef HanningFourierSet < ni.glm.bf.FourierSet	
	methods (Access = protected)
		function this = setColumnNames (this)
			this.column = ["HanningWindow", reshape(["HanningSine"; "HanningCosine"] + (1:this.order), 1, [])];
		end
		
		function bf = getBf (this, dt, ~)
			pst			= (0:dt:this.windowLength)';
			pst			= pst/max(pst);
			g			= (1 - cos(2*pi*pst))/2;
			bf			= [g, zeros(size(pst,1), this.order*2)];
			for i = 1:this.order
				bf(:,[i*2,i*2+1]) = [g.*sin(i*2*pi*pst), g.*cos(i*2*pi*pst)];
			end
		end
	end
end
