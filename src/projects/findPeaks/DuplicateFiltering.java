package src.projects.findPeaks;

import java.util.HashMap;
import java.util.Iterator;
import java.util.LinkedList;

import src.lib.IterableIterator;
import src.lib.objects.AlignedRead;

/**
 * Find peaks library for filtering duplicates
 * @author afejes
 * @version $Revision: 2935 $
 */

public class DuplicateFiltering {
 
	private DuplicateFiltering() {}
	
	public static LinkedList<AlignedRead> simplefilter(LinkedList<AlignedRead> cur_reads) {
		LinkedList<AlignedRead> filtered = new LinkedList<AlignedRead>();
		HashMap<String, AlignedRead> filterstore = new HashMap<String, AlignedRead>();
		for (AlignedRead ar : cur_reads) {
			String key = Integer.toString(ar.get_alignStart()) + ar.get_direction();
			if (filterstore.containsKey(key)) {
				if (filterstore.get(key).get_score() > ar.get_score()) {
					filterstore.put(key, ar);	
				}
			} else {
				filterstore.put(key, ar);
			}
		}
		Iterator<String> keys = filterstore.keySet().iterator();
		for (String k : new IterableIterator<String>(keys)) {
			filtered.add(filterstore.get(k));
		}
		return filtered;
	}
	
		
	
}
