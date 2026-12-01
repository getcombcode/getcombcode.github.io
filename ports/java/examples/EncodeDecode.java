// Comb Code Java example: encode a text payload to a PNG, decode it back.
import javax.imageio.ImageIO;
import java.io.File;
import java.nio.charset.StandardCharsets;

public class EncodeDecode {
    public static void main(String[] args) throws Exception {
        String text = "Hello from Comb Code";
        byte[] payload = text.getBytes(StandardCharsets.UTF_8);

        // Encode: automatic size, 20% repair data, color mode, 12 px per cell unit.
        Comb.Code code = Comb.encode(payload, -1, 1, 0, 0, 0);
        ImageIO.write(Comb.render(code, 12), "png", new File("hello.png"));
        System.out.println("encoded " + payload.length + " bytes -> hello.png");

        // Decode it back. The payload is only returned when its CRC-32 passes.
        Comb.Decoded d = Comb.decodeImage(ImageIO.read(new File("hello.png")));
        String out = new String(d.payload, StandardCharsets.UTF_8);
        System.out.println("decoded " + d.payload.length + " bytes: " + out);

        boolean ok = out.equals(text);
        System.out.println("round-trip " + (ok ? "OK" : "MISMATCH"));
        System.exit(ok ? 0 : 1);
    }
}
