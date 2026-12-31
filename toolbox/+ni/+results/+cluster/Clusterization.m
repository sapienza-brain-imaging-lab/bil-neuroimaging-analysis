classdef Clusterization < ni.dataset.cluster.Clusterization
	properties (Access = private)
		% The minimum extent of each cluster above the height threshold: it
		% differs between volume and surface. If empty, there is none
		clusterExtentThreshold(1,:)	double = []
	end

	methods
		function this = Clusterization (dataset, arg)
			arguments
				dataset(1,1)	ni.results.StatisticalMap
			end

			arguments (Repeating)
				arg
			end

			this = this@ni.dataset.cluster.Clusterization(dataset, arg{:});
		end
	end
	
	methods (Access = ?ni.results.StatisticalMap)
		function setClusterExtentThreshold (this, extent)
			this.clusterExtentThreshold = extent;
			resetClusterFiltering(this);
		end
	end

	methods (Access = protected)
		function valid = findValidClusters (this, clusterSize)
			valid = findValidClusters@ni.dataset.cluster.Clusterization(this, clusterSize);
			if ~isempty(this.clusterExtentThreshold)
				valid = valid & clusterSize >= this.clusterExtentThreshold;
			end
		end

		function cluster = makeClusterObject (this)
			cluster = ni.results.cluster.Cluster(this);
		end
		
		function peak = makePeakObject (this)
			peak = ni.results.cluster.Peak(this);
		end
		
		function basin = makeBasinObject (this)
			basin = ni.results.cluster.Basin(this);
		end

		function data = getRawData (this)
			data = getRawData(this.dataset);
		end

		function mask = getMask (this)
			mask = getHeightMask(this.dataset);
		end
	end
end
