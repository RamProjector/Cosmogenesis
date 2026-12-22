//! Regression coverage for mutually exclusive advancement modes.
#[cfg(test)]
mod tests {
    use crate::app::App;
    use std::path::PathBuf;

    fn small_app() -> App {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
        App::new(
            &root.join("configs/first_cosmology.toml"),
            None,
            (64, 64),
            1.0e20,
        )
        .expect("small demonstration app starts")
    }

    #[test]
    fn pause_cancels_playback_campaign_and_queued_steps() {
        let mut app = small_app();
        app.play();
        assert_eq!(app.advancement_status(), "EVOLVING");

        let current_z = app.scene.meta.redshift;
        app.request_target_z_budget(current_z - 1.0, 10).unwrap();
        assert_eq!(app.advancement_status(), "RUNNING TO REDSHIFT");
        assert_eq!(
            app.state_json()["sim"]["advancement_status"],
            "RUNNING TO REDSHIFT"
        );
        assert!(!app.playing);

        app.queue_steps(7);
        assert_eq!(app.advancement_status(), "PROCESSING QUEUED STEPS");
        assert_eq!(app.queued_steps, 7);
        assert!(app.campaign.is_none());

        app.pause();
        assert_eq!(app.advancement_status(), "PAUSED");
        assert_eq!(app.queued_steps, 0);
        assert!(app.campaign.is_none());
        assert!(!app.playing);

        // Play replaces either finite advancement mode rather than running
        // contradictory pathways simultaneously.
        let next_target = app.scene.meta.redshift - 1.0;
        app.request_target_z_budget(next_target, 10).unwrap();
        app.play();
        assert_eq!(app.advancement_status(), "EVOLVING");
        assert!(app.campaign.is_none());
        app.queue_steps(3);
        app.play();
        assert_eq!(app.advancement_status(), "EVOLVING");
        assert_eq!(app.queued_steps, 0);
    }

    #[test]
    fn fatal_error_cancels_pending_advancement_and_play_rejects_error_state() {
        let mut app = small_app();
        let target_z = app.scene.meta.redshift - 1.0;
        app.request_target_z_budget(target_z, 10).unwrap();
        app.record_error("synchronization", "injected test failure");
        assert_eq!(app.advancement_status(), "ERROR");
        assert!(app.campaign.is_none());
        assert_eq!(app.queued_steps, 0);
        app.play();
        assert!(!app.playing);
        app.pause();
        assert_eq!(app.advancement_status(), "ERROR");

        app.clear_error();
        app.queue_steps(4);
        app.record_error("simulation", "injected queued-step failure");
        assert_eq!(app.advancement_status(), "ERROR");
        assert_eq!(app.queued_steps, 0);
    }

    #[test]
    fn campaign_completes_and_returns_to_paused_state() {
        let mut app = small_app();
        let current_z = app.scene.meta.redshift;
        app.campaign = Some(crate::app::Campaign {
            target_z: current_z,
            max_steps: 5,
            taken: 0,
        });
        assert_eq!(app.advancement_status(), "RUNNING TO REDSHIFT");
        app.tick(1.0 / 30.0);
        assert_eq!(app.advancement_status(), "PAUSED");
        assert!(app.campaign.is_none());
    }

    #[test]
    fn pause_before_next_scheduled_play_tick_prevents_advancement() {
        let mut app = small_app();
        app.play();
        app.pause();
        let before = app.scene.meta.step;
        for _ in 0..30 {
            app.tick(1.0 / 30.0);
        }
        assert_eq!(app.scene.meta.step, before);
    }

    #[test]
    fn scene_snapshot_uses_stable_ids_and_dual_precision_coordinates() {
        let app = small_app();
        let scene = app.scene_json();
        assert_eq!(scene["revision"], app.scene.epoch);
        let first = &scene["placed"][0];
        assert!(first["id"]["category"].is_string());
        assert!(first["id"]["id"].is_u64());
        assert!(first["position"]["cell"][0].is_string());
        assert!(first["position"]["offset_m"][0].is_number());
        assert!(first["geometry"].is_string());
    }

    #[test]
    fn initial_scene_sync_is_authoritative_snapshot_then_contiguous_updates() {
        let mut app = small_app();
        let initial = app.scene_sync_since(None);
        assert_eq!(initial["kind"], "snapshot");
        assert_eq!(initial["revision"], app.scene.epoch);
        assert_eq!(initial["scene"]["revision"], app.scene.epoch);
        let cursor = app.scene.epoch;
        app.sync_scene().expect("sync current scene");
        let batch = app.scene_sync_since(Some(cursor));
        assert_eq!(batch["kind"], "updates");
        assert_eq!(batch["updates"][0]["from_revision"], cursor);
        assert_eq!(batch["updates"][0]["revision"], cursor + 1);
        assert_eq!(batch["revision"], cursor + 1);
        assert_eq!(app.scene_sync_since(Some(cursor + 5))["kind"], "snapshot");
    }

    #[test]
    fn scene_delta_tracks_object_create_update_move_and_delete_by_stable_id() {
        let object = |name: &str, x: f64| {
            serde_json::json!({
                "id":{"category":"particle","id":7}, "name":name,
                "position":{"cell":["0","0","0"],"offset_m":[x,0.0,0.0]}
            })
        };
        let empty = serde_json::json!({"placed":[],"unplaced":[]});
        let one = serde_json::json!({"placed":[object("a",1.0)],"unplaced":[]});
        let updated = serde_json::json!({"placed":[object("b",2.0)],"unplaced":[]});
        let created = crate::app::scene_delta(&empty, &one, 0, 1);
        assert_eq!(created["ops"][0]["op"], "create");
        let moved = crate::app::scene_delta(&one, &updated, 1, 2);
        assert_eq!(moved["ops"][0]["op"], "update");
        assert_eq!(moved["ops"][0]["object"]["position"]["offset_m"][0], 2.0);
        let deleted = crate::app::scene_delta(&updated, &empty, 2, 3);
        assert_eq!(deleted["ops"][0]["op"], "delete");
        assert_eq!(deleted["ops"][0]["id"]["id"], 7);

        let placed = |position: f64, visible: bool, parents: serde_json::Value| {
            serde_json::json!({
                "id":{"category":"galaxy","id":9}, "position":{"offset_m":[position,0.0,0.0]},
                "visible":visible, "parents":parents, "events":[]
            })
        };
        let a =
            serde_json::json!({"placed":[placed(0.0,true,serde_json::json!([]))],"unplaced":[]});
        let moved =
            serde_json::json!({"placed":[placed(3.0,true,serde_json::json!([]))],"unplaced":[]});
        let visibility =
            serde_json::json!({"placed":[placed(0.0,false,serde_json::json!([]))],"unplaced":[]});
        let relationship = serde_json::json!({"placed":[placed(0.0,true,serde_json::json!([{"id":1}]))],"unplaced":[]});
        assert_eq!(
            crate::app::scene_delta(&a, &moved, 0, 1)["ops"][0]["op"],
            "transform"
        );
        assert_eq!(
            crate::app::scene_delta(&a, &visibility, 0, 1)["ops"][0]["op"],
            "visibility"
        );
        assert_eq!(
            crate::app::scene_delta(&a, &relationship, 0, 1)["ops"][0]["op"],
            "relationship"
        );
    }

    #[test]
    fn scene_update_history_is_bounded_and_old_cursor_gets_snapshot() {
        let mut app = small_app();
        let old = app.scene.epoch;
        for _ in 0..(crate::app::MAX_SCENE_UPDATE_HISTORY + 4) {
            app.sync_scene().expect("sync");
        }
        assert_eq!(
            app.scene_updates.len(),
            crate::app::MAX_SCENE_UPDATE_HISTORY
        );
        assert!(app.scene_update_bytes <= crate::app::MAX_SCENE_UPDATE_HISTORY_BYTES);
        assert_eq!(app.scene_sync_since(Some(old))["kind"], "snapshot");
    }

    #[test]
    fn picking_uses_the_rendered_frame_pick_plane() {
        let mut app = small_app();
        app.render_latest_frame();
        let object = app.scene.placed.first().expect("placed object");
        let category = crate::scene::category_label(object.record.id.category);
        let id = object.record.id.id;
        let screen = app
            .project_record(category, id, 64.0, 64.0)
            .expect("visible object");
        let (x, y) = (screen[0].floor() as usize, screen[1].floor() as usize);
        let expected = app
            .framebuffer
            .pick_at(x, y)
            .filter(|pick_id| *pick_id != 0)
            .and_then(|pick_id| app.scene.placed.get(pick_id as usize - 1))
            .map(|o| crate::app::RecordKey::of(&o.record));
        assert_eq!(app.pick_resolution_at(x, y), expected);
    }

    #[test]
    fn explicit_step_after_pause_is_permitted() {
        let mut app = small_app();
        app.play();
        app.pause();
        let before = app.scene.meta.step;
        app.step_simulation(1).expect("manual step after pause");
        assert!(app.scene.meta.step > before);
        assert_eq!(app.advancement_status(), "PAUSED");
    }
}
