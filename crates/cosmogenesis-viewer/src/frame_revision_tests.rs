#[cfg(test)]
mod tests {
    use crate::server::{
        frame_after_revision, frame_generation_from_target, frame_is_unchanged, respond_frame,
    };
    use std::io::Read;
    use std::net::{TcpListener, TcpStream};

    #[test]
    fn frame_cursor_parses_revision_without_assuming_adjacent_frames() {
        assert_eq!(frame_after_revision("/api/frame.png?after=10"), Some(10));
        assert_eq!(
            frame_after_revision("/api/frame.png?after=10&x=1"),
            Some(10)
        );
        assert_eq!(
            frame_after_revision("/api/frame.png?x=1&after=20"),
            Some(20)
        );
        assert_eq!(frame_after_revision("/api/frame.png?after=bad"), None);
        assert_eq!(frame_after_revision("/api/frame.png"), None);
        assert_eq!(
            frame_generation_from_target("/api/frame.png?after=30&generation=old"),
            Some("old")
        );
        assert!(frame_is_unchanged(Some(30), Some("run-a"), 30, "run-a"));
        assert!(!frame_is_unchanged(Some(30), Some("run-a"), 30, "run-b"));
        // Skipped revisions are coalesced into one response with the latest ID.
        assert!(!frame_is_unchanged(Some(10), Some("run-a"), 20, "run-a"));
        assert!(!frame_is_unchanged(Some(0), Some("run-a"), 0, "run-a"));
    }

    #[test]
    fn response_publishes_latest_frame_revision_and_generation() {
        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let mut client = TcpStream::connect(listener.local_addr().unwrap()).unwrap();
        let (mut server, _) = listener.accept().unwrap();
        respond_frame(&mut server, "200 OK", b"png", 20, "generation-b").unwrap();
        drop(server);
        let mut response = Vec::new();
        client.read_to_end(&mut response).unwrap();
        let response = String::from_utf8(response).unwrap();
        assert!(response.contains("X-Frame-Id: 20\r\n"));
        assert!(response.contains("X-Frame-Generation: generation-b\r\n"));
        assert!(response.ends_with("\r\n\r\npng"));
    }
}
