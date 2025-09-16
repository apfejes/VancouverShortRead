package src.projects.VariationDatabase.LocationIterators;

import java.util.Iterator;

import src.projects.VariationDatabase.objects.Location;



/**
 * AligneReadsIterator is an Iterator that also contain a File reader.
 * It can read alignedreads from different alignment formats.
 * @author tcezard
 * @version $Revision: 2928 $
 *
 */
public interface LocationIterator extends Iterator<Location>
{
	/**
	 * Close the file reader and other specific stuff.
	 * @param verbose
	 */
	void close(boolean verbose);
	
}
