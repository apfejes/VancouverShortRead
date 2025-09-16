package src.lib;

import java.util.Iterator;

/**
 * 
 * @author 
 * @version $Revision: 2530 $
 * @param <T>
 */
public final class IterableIterator<T> implements Iterable<T> {
	private Iterator<T> iterator;
	
	public IterableIterator(Iterator<T> iterator) {
		this.iterator = iterator;
	}
	public Iterator<T> iterator() {
		return iterator;
	}
}