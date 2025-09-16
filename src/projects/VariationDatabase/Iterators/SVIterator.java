package src.projects.VariationDatabase.Iterators;

import java.util.Iterator;

import src.projects.VariationDatabase.objects.SV;

/**
 * AligneReadsIterator is an Iterator that also contain a File reader.
 * It can read alignedreads from different alignment formats.
 * @author tcezard
 * @version $Revision: 2928 $
 *
 */
public interface SVIterator extends Iterator<SV>
{
	/**
	 * Close the file reader and other specific stuff.
	 * @param verbose
	 */
	void close(boolean verbose);
	
}
