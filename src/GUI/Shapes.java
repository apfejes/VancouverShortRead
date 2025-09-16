package src.GUI;

import javax.swing.*;


/**
 * Code used for learning how to write GUIs.  Not really functional
 * @author afejes
 * @version $Revision$
 */
public class Shapes {

	
	private Shapes() {}
	
	/**
	 * @param args
	 */
	public static void main(String[] args) {
		JFrame frame = new JFrame("Test");
		frame.setVisible(true);
		frame.setSize(400,200);
		frame.setDefaultCloseOperation(JFrame.EXIT_ON_CLOSE);
		Drawing o = new Drawing();
		frame.add(o);
		o.redo();
	}

}
