function [folds, nfolds] = automatic_folding (labelIndices)
	folds = zeros(size(labelIndices));
	nfolds = zeros(max(labelIndices), 1);
	for i=1:length(labelIndices)
		j = labelIndices(i);
		nfolds(j) = nfolds(j) + 1;
		folds(i) = nfolds(j);
	end
	nfolds = unique(nfolds);
	if ~isscalar(nfolds)
		log.warn("Auto-folding not possible because conditions do not appear the same number of times.");
		folds(:) = 1;
		nfolds = 1;
	end
end