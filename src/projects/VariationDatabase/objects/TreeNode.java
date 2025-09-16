package src.projects.VariationDatabase.objects;


import java.util.HashSet;
import java.util.Iterator;

/**
 * TreeNode is an object used by the Overlap Identifier. It creates a simple
 * binary tree for storing objects that are either in (Yes) or not in (No) the
 * dataset of interest
 * 
 * @author afejes
 * @version $Revision: 3612 $ 
 */
public class TreeNode implements Iterable<Integer>{
	TreeNode yes = null;
	TreeNode no = null;
	HashSet<Integer> data = null;
	String flags = null;

	public TreeNode(String f) {
		yes = null;
		no = null;
		data = null;
		flags = f;
	}
	
	
	public Iterator<Integer> iterator() {
		return this.data.iterator();
	}
	
	public HashSet<Integer> get_hashset_values() {
		if (this.data != null) {
			// ESCA-JAVA0259:
			return this.data;
		} else { 
			return null;
		}
	}
	
	public boolean contains(int value) {
		if (this.data.contains(new Integer(value))) {
			return true;
		}
		return false;
	}
	
	public void pushdown_to_no() {
		if (this.data != null) {
			TreeNode t = this.moveto_node_no();
			t.data = this.data;
			this.data = null;
		}
	}
	
	
	public void Add(int new_value) {
		if (this.data == null) {
			this.data = new HashSet<Integer>();
		}
		this.data.add(new Integer(new_value));
	}

	public String get_flags() {
		return this.flags;
	}
	
	public int get_values_size() {
		if (this.data != null) {
			return this.data.size();	
		} else {
			return 0;
		}
	}
	
	
	/**
	 * Move to node no, and create a node if not yet in existance
	 * @return
	 */
	public TreeNode moveto_node_no () {
		if (this.no == null) {
			this.no = new TreeNode(this.flags + ",0");
		}
		return this.no;
	}
	
	/**
	 * get node at no, return null if not yet in existance
	 * @return
	 */
	public TreeNode get_node_no () {
		return this.no;
	}
	
	/**
	 * Move to node yes, and create a node if not yet in existance
	 * @return
	 */
	public TreeNode moveto_node_yes () {
		if (this.yes == null) {
			this.yes = new TreeNode(this.flags + ",1");
		}
		return this.yes;
	}
	
	/**
	 * get node at yes, return null if not yet in existance
	 * @return
	 */
	public TreeNode get_node_yes () {
		return this.yes;
	}
	
	
	public void AddBatch(Integer[] batch) {
		if (this.data == null) {
			this.data = new HashSet<Integer>();
/*			System.out.println("Added new data for node: " + this.flags);*/
		} 
		for (Integer b : batch) {
			this.data.add(b);
		}
/*		System.out.println("this.data is now " + this.data.size() + " elements");*/
	}
	
	
	public void Move_to_yes(int value) {
		if (this.data.contains(new Integer(value))) {
			if (this.yes == null) {
				this.yes = new TreeNode(this.flags + ",1");
			}
			this.yes.Add(new Integer(value));
			this.data.remove(new Integer(value));
		} 
	}


	
	/*public static void Tree_Status(TreeNode t) {
		System.out.println(t.flags);
		if (t.yes == null) {
			System.out.println("yes:  null");
		} else {
			System.out.println("yes:  not null");
		}
		if (t.no == null) {
			System.out.println("no:   null");
		} else {
			System.out.println("no:   not null");
		}
		if (t.data == null) {
			System.out.println("data: null");
		} else {
			System.out.println("data: " + t.data.size() + " elements");
		}
		if (t.yes != null) {
			Tree_Status(t.yes);
		}
		if (t.no != null) {
			Tree_Status(t.no);
		}	
	}
	*/
	

}
