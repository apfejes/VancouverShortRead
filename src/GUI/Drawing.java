package src.GUI;

import java.awt.Color;
import java.awt.Graphics;
import javax.swing.*;



/**
 * This is a skeleton for creating GUIs for applications in this package.  
 * @author afejes
 * @version $Revision$
 *
 */
public class Drawing extends JPanel{

	/**
	 * 
	 */
	private static final long serialVersionUID = 5809587420360949857L;

	public Drawing() {
		repaint();
	}
	
	public void redo() {
		repaint();
	}
	
	
	public void paintComponent(Graphics g) {	
		super.paintComponent(g);
		g.setColor(Color.BLUE);
		g.fillRect(10, 15, 100, 20);
	}
	
}
