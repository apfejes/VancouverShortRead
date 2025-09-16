package src.projects.MutationAnalysis.Iterators;

import src.projects.MutationAnalysis.objects.VariationAnnotationRecord;

public interface VariationAnnotationItrInterface extends Iterable<VariationAnnotationRecord> {
	public String getHeader();
	public void close();
	boolean hasNext();
	VariationAnnotationRecord next();
}
