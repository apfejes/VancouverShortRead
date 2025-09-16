package src.lib;

/**
 * This class provides a sorted linked list object
 * @author tcezard
 * @version $Revision: 2869 $
 *
 */
public class SortedLinkedList<E extends Comparable<E>> {
	private SortedListItem<E> start; // First ListIem in the list.
	private SortedListItem<E> end; // Last ListIem in the list.
	private int size; // size of the list

	public SortedLinkedList() {
		start = null;
		end = start;
	}

	// Constructor to create a list containing one object:
	public SortedLinkedList(E item) {
		start = new SortedListItem<E>(item); // item is the start
		end = start; // as well as the end
		size = 1;
	}

	public SortedLinkedList(E[] items) {
		// Create a one item list:
		start = new SortedListItem<E>(items[0]); // First item is the start
		end = start; // as well as the end.

		// Now add the other items:
		for (int i = 1; i < items.length; i++) {
			addItem(items[i]);
		}
	}

	// Add an item object to the list:
	public void addItem(E item) {
		if (start == null) {
			start = new SortedListItem<E>(item);
			end = start;
		} else {
			SortedListItem<E> new_item = new SortedListItem<E>(item);
			SortedListItem<E> previous = get_current_location_for(new_item);
			SortedListItem<E> next = null;
			new_item.setPrevious(previous);
			if (previous == null) {
				next = start;
				start = new_item;
			} else {
				next = previous.getNext();
				previous.setNext(new_item);
			}
			new_item.setNext(next);
			if (next == null) {
				end = new_item;
			} else {
				new_item.getNext().setPrevious(new_item);
			}
		}
		size++;
	}

	private SortedListItem<E> get_current_location_for(SortedListItem<E> item) {
		SortedListItem<E> current_from_start = start;
		SortedListItem<E> current_from_end = end;
		boolean found_start = false;
		boolean found_end = false;
		while (!found_start && !found_end) {
			int res = current_from_start.compareTo(item);
			if (res == -1) {

				current_from_start = current_from_start.getNext();
			} else {
				found_start = true;
			}
			res = current_from_end.compareTo(item);
			if (res == 1) {
				current_from_end = current_from_end.getPrevious();
			} else {
				found_end = true;
			}
		}
		if (found_start) {
			return current_from_start.getPrevious();
		} else {
			return current_from_end;
		}
	}

	// Get the first object in the list:
	public E getFirst() {
		return start.getObject();
	}

	// Additional method to get the last object in the list: ***
	public E getLast() {
		return end.getObject();
	}

	public E removeFirst() {
		E to_return = null;
		if (size > 0) {
			SortedListItem<E> new_start = start.getNext();
			if (new_start != null) {
				new_start.setPrevious(null);
			}
			to_return = start.getObject();
			start = new_start;
			size--;
		}
		return to_return;
	}

	public E removeLast() {
		E to_return = null;
		if (size > 0) {
			SortedListItem<E> new_end = end.getPrevious();
			if (new_end != null) {
				new_end.setNext(null);
			}
			to_return = end.getObject();
			end = new_end;
		}
		return to_return;
	}

	public int getSize() {
		return size;
	}

	public String toString() {
		StringBuffer buffer = new StringBuffer(size + " elements in the list\n");
		SortedListItem<E> current = start;
		while (current != null) {
			buffer.append(current.toString() + "\n");
			current = current.getNext();
		}
		return buffer.toString();
	}

/*	public static void main(String[] args) {
		SortedLinkedList<Integer> list = new SortedLinkedList<Integer>();
		list.addItem(88);
		list.addItem(4);
		System.out.println(list);
		list.addItem(5);
		System.out.println(list);
		list.addItem(5);
		System.out.println(list);
		list.addItem(7);
		System.out.println(list);
		list.addItem(2);
		System.out.println(list);
		list.removeFirst();
		System.out.println(list);
		list.removeFirst();
		System.out.println(list);
		list.removeLast();
		System.out.println(list);
	}
*/
}
