package src.lib;


/**
 * This class provides the basic class method for the SortedLinkedList
 * @author tcezard
 * @version $Revision: 2869 $
 *
 */
public class SortedListItem<E extends Comparable<E>> implements Comparable<SortedListItem<E>>
{
	SortedListItem<E> next = null;             // Refers to next item in the list.
	SortedListItem<E> previous = null;         // Refers to the previous item.       ***
	E item;               // The item for this ListItem.

	/**
	 * Constructor: 
	 * @param item
	 */
	public SortedListItem(E item)
	{
		this.item = item;        // Store the item.
		next = previous = null;  // Set next and previous to null.      ***
	}
	
	/**
	 * Set the pointer to the next ListItem:
	 * @param next
	 */
	public void setNext(SortedListItem<E> next)
	{
		this.next = next;        // Store reference to the next item.
	}

	/**
	 * Additional method to set the pointer to the previous ListItem:  ***
	 * @param previous
	 */
	public void setPrevious(SortedListItem<E> previous)
	{
		this.previous = previous; // Store reference to the previous item.
	}

	/**
	 * Get the next item in the list:
	 * @return
	 */
	public SortedListItem<E> getNext()
	{
		return next;
	}

	/**
	 * Additional method to get the previous item in the list:         ***
	 * @return
	 */
	public SortedListItem<E> getPrevious()
	{
		return previous;
	  }

	/**
	 * Get the object for this item:
	 * @return
	 */
	public E getObject()
	{
		return item;
	}

	/**
	 * Return class name & object:
	 * @return
	 */
	public String toString()
	{
	  return "ListItem " + item;
	}
	
	@Override
	public int compareTo(SortedListItem<E> listItem)
	{
		return getObject().compareTo(listItem.getObject());
	}
}

	
