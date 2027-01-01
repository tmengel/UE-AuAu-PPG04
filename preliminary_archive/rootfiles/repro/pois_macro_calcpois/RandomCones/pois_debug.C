#ifdef __CLING__
#pragma cling optimize(0)
#endif
void pois_debug()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:24:40 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,800);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-17.108,-0.07500002,91.462,6.425);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_poission_total_fx1013[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_poission_total_fy1013[9] = { 4.962178, 4.512191, 3.857012, 3.145587, 2.567767, 2.085803, 1.696882, 1.400386, 1.199655 };
   Double_t g_poission_total_fex1013[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_poission_total_fey1013[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   TGraphErrors *gre = new TGraphErrors(9,g_poission_total_fx1013,g_poission_total_fy1013,g_poission_total_fex1013,g_poission_total_fey1013);
   gre->SetName("g_poission_total");
   gre->SetTitle("Graph");
   gre->SetLineStyle(0);
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_total1013 = new TH1F("Graph_g_poission_total1013","Graph",100,0,82.25);
   Graph_g_poission_total1013->SetMinimum(0.9);
   Graph_g_poission_total1013->SetMaximum(6.1);
   Graph_g_poission_total1013->SetDirectory(nullptr);
   Graph_g_poission_total1013->SetStats(0);
   Graph_g_poission_total1013->SetLineWidth(2);
   Graph_g_poission_total1013->SetMarkerStyle(20);
   Graph_g_poission_total1013->SetMarkerSize(1.2);
   Graph_g_poission_total1013->GetXaxis()->SetRange(0,98);
   Graph_g_poission_total1013->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_total1013->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_total1013->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_total1013->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_total1013->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_total1013->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_total1013->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_total1013->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_total1013->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_total1013->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_total1013->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_total1013->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_total1013->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_total1013->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_total1013->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_total1013);
   
   gre->Draw("al");
   
   Double_t g_poission_v2_star_fx1014[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_poission_v2_star_fy1014[9] = { 5.411536, 5.201725, 4.707584, 3.943134, 3.136646, 2.41212, 1.853958, 1.468896, 1.234053 };
   Double_t g_poission_v2_star_fex1014[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_poission_v2_star_fey1014[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_poission_v2_star_fx1014,g_poission_v2_star_fy1014,g_poission_v2_star_fex1014,g_poission_v2_star_fey1014);
   gre->SetName("g_poission_v2_star");
   gre->SetTitle("Graph");

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_v2_star1014 = new TH1F("Graph_g_poission_v2_star1014","Graph",100,0,82.25);
   Graph_g_poission_v2_star1014->SetMinimum(0.9);
   Graph_g_poission_v2_star1014->SetMaximum(6.1);
   Graph_g_poission_v2_star1014->SetDirectory(nullptr);
   Graph_g_poission_v2_star1014->SetStats(0);
   Graph_g_poission_v2_star1014->SetLineWidth(2);
   Graph_g_poission_v2_star1014->SetMarkerStyle(20);
   Graph_g_poission_v2_star1014->SetMarkerSize(1.2);
   Graph_g_poission_v2_star1014->GetXaxis()->SetRange(0,98);
   Graph_g_poission_v2_star1014->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_v2_star1014->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_v2_star1014->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_v2_star1014->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v2_star1014->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_v2_star1014->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_v2_star1014->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_v2_star1014->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_v2_star1014->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v2_star1014->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_v2_star1014->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_v2_star1014->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_v2_star1014->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_v2_star1014->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_v2_star1014->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_v2_star1014);
   
   gre->Draw("l");
   
   Double_t g_poission_v3_star_fx1015[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_poission_v3_star_fy1015[9] = { 5.549673, 5.335771, 4.812453, 4.009034, 3.1759, 2.432295, 1.862233, 1.471324, 1.234846 };
   Double_t g_poission_v3_star_fex1015[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_poission_v3_star_fey1015[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_poission_v3_star_fx1015,g_poission_v3_star_fy1015,g_poission_v3_star_fex1015,g_poission_v3_star_fey1015);
   gre->SetName("g_poission_v3_star");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#3366ff");
   gre->SetLineColor(ci);
   gre->SetLineStyle(2);
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_v3_star1015 = new TH1F("Graph_g_poission_v3_star1015","Graph",100,0,82.25);
   Graph_g_poission_v3_star1015->SetMinimum(0.9);
   Graph_g_poission_v3_star1015->SetMaximum(6.1);
   Graph_g_poission_v3_star1015->SetDirectory(nullptr);
   Graph_g_poission_v3_star1015->SetStats(0);
   Graph_g_poission_v3_star1015->SetLineWidth(2);
   Graph_g_poission_v3_star1015->SetMarkerStyle(20);
   Graph_g_poission_v3_star1015->SetMarkerSize(1.2);
   Graph_g_poission_v3_star1015->GetXaxis()->SetRange(0,98);
   Graph_g_poission_v3_star1015->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_v3_star1015->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_v3_star1015->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_v3_star1015->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v3_star1015->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_v3_star1015->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_v3_star1015->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_v3_star1015->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_v3_star1015->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v3_star1015->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_v3_star1015->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_v3_star1015->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_v3_star1015->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_v3_star1015->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_v3_star1015->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_v3_star1015);
   
   gre->Draw("l");
   
   Double_t g_poission_nfired_fx1016[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_poission_nfired_fy1016[9] = { 5.029842, 4.576931, 3.91565, 3.198489, 2.614821, 2.125935, 1.730342, 1.428699, 1.224403 };
   Double_t g_poission_nfired_fex1016[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_poission_nfired_fey1016[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_poission_nfired_fx1016,g_poission_nfired_fy1016,g_poission_nfired_fex1016,g_poission_nfired_fey1016);
   gre->SetName("g_poission_nfired");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#00ffff");
   gre->SetLineColor(ci);
   gre->SetLineStyle(3);
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_nfired1016 = new TH1F("Graph_g_poission_nfired1016","Graph",100,0,82.25);
   Graph_g_poission_nfired1016->SetMinimum(0.9);
   Graph_g_poission_nfired1016->SetMaximum(6.1);
   Graph_g_poission_nfired1016->SetDirectory(nullptr);
   Graph_g_poission_nfired1016->SetStats(0);
   Graph_g_poission_nfired1016->SetLineWidth(2);
   Graph_g_poission_nfired1016->SetMarkerStyle(20);
   Graph_g_poission_nfired1016->SetMarkerSize(1.2);
   Graph_g_poission_nfired1016->GetXaxis()->SetRange(0,98);
   Graph_g_poission_nfired1016->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_nfired1016->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_nfired1016->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_nfired1016->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_nfired1016->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_nfired1016->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_nfired1016->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_nfired1016->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_nfired1016->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_nfired1016->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_nfired1016->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_nfired1016->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_nfired1016->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_nfired1016->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_nfired1016->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_nfired1016);
   
   gre->Draw("l");
   
   Double_t g_poission_nalive_fx1017[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_poission_nalive_fy1017[9] = { 4.996307, 4.543486, 3.881641, 3.165683, 2.584176, 2.099137, 1.707721, 1.409332, 1.207312 };
   Double_t g_poission_nalive_fex1017[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_poission_nalive_fey1017[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_poission_nalive_fx1017,g_poission_nalive_fy1017,g_poission_nalive_fex1017,g_poission_nalive_fey1017);
   gre->SetName("g_poission_nalive");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#cc00ff");
   gre->SetLineColor(ci);
   gre->SetLineStyle(4);
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_nalive1017 = new TH1F("Graph_g_poission_nalive1017","Graph",100,0,82.25);
   Graph_g_poission_nalive1017->SetMinimum(0.9);
   Graph_g_poission_nalive1017->SetMaximum(6.1);
   Graph_g_poission_nalive1017->SetDirectory(nullptr);
   Graph_g_poission_nalive1017->SetStats(0);
   Graph_g_poission_nalive1017->SetLineWidth(2);
   Graph_g_poission_nalive1017->SetMarkerStyle(20);
   Graph_g_poission_nalive1017->SetMarkerSize(1.2);
   Graph_g_poission_nalive1017->GetXaxis()->SetRange(0,98);
   Graph_g_poission_nalive1017->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_nalive1017->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_nalive1017->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_nalive1017->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_nalive1017->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_nalive1017->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_nalive1017->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_nalive1017->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_nalive1017->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_nalive1017->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_nalive1017->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_nalive1017->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_nalive1017->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_nalive1017->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_nalive1017->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_nalive1017);
   
   gre->Draw("l");
   
   Double_t g_poission_calo_hists_fx1018[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_poission_calo_hists_fy1018[9] = { 5.120422, 4.68418, 4.054717, 3.382525, 2.850889, 2.423832, 2.096862, 1.863781, 1.71733 };
   Double_t g_poission_calo_hists_fex1018[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_poission_calo_hists_fey1018[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_poission_calo_hists_fx1018,g_poission_calo_hists_fy1018,g_poission_calo_hists_fex1018,g_poission_calo_hists_fey1018);
   gre->SetName("g_poission_calo_hists");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#00ffff");
   gre->SetLineColor(ci);
   gre->SetLineStyle(5);
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_calo_hists1018 = new TH1F("Graph_g_poission_calo_hists1018","Graph",100,0,82.25);
   Graph_g_poission_calo_hists1018->SetMinimum(0.9);
   Graph_g_poission_calo_hists1018->SetMaximum(6.1);
   Graph_g_poission_calo_hists1018->SetDirectory(nullptr);
   Graph_g_poission_calo_hists1018->SetStats(0);
   Graph_g_poission_calo_hists1018->SetLineWidth(2);
   Graph_g_poission_calo_hists1018->SetMarkerStyle(20);
   Graph_g_poission_calo_hists1018->SetMarkerSize(1.2);
   Graph_g_poission_calo_hists1018->GetXaxis()->SetRange(0,98);
   Graph_g_poission_calo_hists1018->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_calo_hists1018->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_calo_hists1018->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_calo_hists1018->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_calo_hists1018->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_calo_hists1018->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_calo_hists1018->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_calo_hists1018->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_calo_hists1018->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_calo_hists1018->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_calo_hists1018->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_calo_hists1018->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_calo_hists1018->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_calo_hists1018->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_calo_hists1018->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_calo_hists1018);
   
   gre->Draw("l");
   
   Double_t g_poission_v2_phenix_fx1019[80] = { 1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5, 9.5, 10.5, 11.5, 12.5, 13.5, 14.5, 15.5, 16.5, 17.5,
   18.5, 19.5, 20.5, 21.5, 22.5, 23.5, 24.5, 25.5, 26.5, 27.5, 28.5, 29.5, 30.5, 31.5, 32.5, 33.5,
   34.5, 35.5, 36.5, 37.5, 38.5, 39.5, 40.5, 41.5, 42.5, 43.5, 44.5, 45.5, 46.5, 47.5, 48.5, 49.5,
   50.5, 51.5, 52.5, 53.5, 54.5, 55.5, 56.5, 57.5, 58.5, 59.5, 60.5, 61.5, 62.5, 63.5, 64.5, 65.5,
   66.5, 67.5, 68.5, 69.5, 70.5, 71.5, 72.5, 73.5, 74.5, 75.5, 76.5, 77.5, 78.5, 79.5, 80.5 };
   Double_t g_poission_v2_phenix_fy1019[80] = { 5.391268, 5.33195, 5.27997, 5.215402, 5.134925, 5.064407, 4.989097, 4.922377, 4.856288, 4.781312, 4.710283, 4.63764, 4.568989, 4.497285, 4.419289, 4.343977, 4.271672,
   4.198059, 4.127779, 4.049404, 3.975888, 3.891087, 3.821182, 3.742332, 3.664375, 3.587212, 3.510476, 3.431607, 3.357587, 3.288857, 3.212461, 3.140971, 3.06367,
   2.995548, 2.921423, 2.852226, 2.777042, 2.707096, 2.643176, 2.578502, 2.510691, 2.446732, 2.390956, 2.328681, 2.269303, 2.210323, 2.154677, 2.105406, 2.054731,
   2.00128, 1.952271, 1.902889, 1.856189, 1.811429, 1.770028, 1.729915, 1.689784, 1.647876, 1.615694, 1.578984, 1.54557, 1.514392, 1.484339, 1.454681, 1.426549,
   1.40059, 1.373446, 1.349975, 1.328939, 1.306086, 1.286448, 1.264645, 1.248243, 1.230427, 1.216004, 1.199985, 1.185628, 1.172904, 1.160233, 1.146197 };
   Double_t g_poission_v2_phenix_fex1019[80] = { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_poission_v2_phenix_fey1019[80] = { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(80,g_poission_v2_phenix_fx1019,g_poission_v2_phenix_fy1019,g_poission_v2_phenix_fex1019,g_poission_v2_phenix_fey1019);
   gre->SetName("g_poission_v2_phenix");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#cc6600");
   gre->SetLineColor(ci);
   gre->SetLineStyle(6);
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_v2_phenix1019 = new TH1F("Graph_g_poission_v2_phenix1019","Graph",100,0,88.4);
   Graph_g_poission_v2_phenix1019->SetMinimum(0.9);
   Graph_g_poission_v2_phenix1019->SetMaximum(6.1);
   Graph_g_poission_v2_phenix1019->SetDirectory(nullptr);
   Graph_g_poission_v2_phenix1019->SetStats(0);
   Graph_g_poission_v2_phenix1019->SetLineWidth(2);
   Graph_g_poission_v2_phenix1019->SetMarkerStyle(20);
   Graph_g_poission_v2_phenix1019->SetMarkerSize(1.2);
   Graph_g_poission_v2_phenix1019->GetXaxis()->SetRange(0,91);
   Graph_g_poission_v2_phenix1019->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_v2_phenix1019->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_v2_phenix1019->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_v2_phenix1019->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v2_phenix1019->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_v2_phenix1019->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_v2_phenix1019->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_v2_phenix1019->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_v2_phenix1019->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v2_phenix1019->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_v2_phenix1019->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_v2_phenix1019->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_v2_phenix1019->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_v2_phenix1019->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_v2_phenix1019->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_v2_phenix1019);
   
   gre->Draw("l");
   
   Double_t g_poission_v3_phenix_fx1020[34] = { 1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33,
   35, 37, 39, 41, 43, 45, 47, 49, 51, 53, 55, 57, 59, 61, 63, 65,
   67 };
   Double_t g_poission_v3_phenix_fy1020[34] = { 5.457969, 5.411741, 5.293534, 5.141104, 5.002137, 4.85097, 4.699894, 4.547138, 4.38984, 4.238031, 4.081306, 3.916232, 3.758443, 3.596901, 3.435577, 3.2866, 3.1331,
   2.985535, 2.837599, 2.694555, 2.559939, 2.432406, 2.309728, 2.190772, 2.086516, 1.981551, 1.882905, 1.793411, 1.711389, 1.632975, 1.562793, 1.499729, 1.440617,
   1.387015 };
   Double_t g_poission_v3_phenix_fex1020[34] = { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
   0 };
   Double_t g_poission_v3_phenix_fey1020[34] = { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
   0 };
   gre = new TGraphErrors(34,g_poission_v3_phenix_fx1020,g_poission_v3_phenix_fy1020,g_poission_v3_phenix_fex1020,g_poission_v3_phenix_fey1020);
   gre->SetName("g_poission_v3_phenix");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#990099");
   gre->SetLineColor(ci);
   gre->SetLineStyle(7);
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_v3_phenix1020 = new TH1F("Graph_g_poission_v3_phenix1020","Graph",100,0,73.6);
   Graph_g_poission_v3_phenix1020->SetMinimum(0.9);
   Graph_g_poission_v3_phenix1020->SetMaximum(6.1);
   Graph_g_poission_v3_phenix1020->SetDirectory(nullptr);
   Graph_g_poission_v3_phenix1020->SetStats(0);
   Graph_g_poission_v3_phenix1020->SetLineWidth(2);
   Graph_g_poission_v3_phenix1020->SetMarkerStyle(20);
   Graph_g_poission_v3_phenix1020->SetMarkerSize(1.2);
   Graph_g_poission_v3_phenix1020->GetXaxis()->SetRange(0,101);
   Graph_g_poission_v3_phenix1020->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_v3_phenix1020->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_v3_phenix1020->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_v3_phenix1020->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v3_phenix1020->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_v3_phenix1020->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_v3_phenix1020->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_v3_phenix1020->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_v3_phenix1020->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v3_phenix1020->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_v3_phenix1020->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_v3_phenix1020->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_v3_phenix1020->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_v3_phenix1020->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_v3_phenix1020->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_v3_phenix1020);
   
   gre->Draw("l");
   
   Double_t g_area_basic_fx1021[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_area_basic_fy1021[9] = { 5.795156, 5.462688, 4.887656, 4.056227, 3.289817, 2.563622, 1.998044, 1.56113, 1.278485 };
   Double_t g_area_basic_fex1021[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_area_basic_fey1021[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_area_basic_fx1021,g_area_basic_fy1021,g_area_basic_fex1021,g_area_basic_fey1021);
   gre->SetName("g_area_basic");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#ff0000");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#ff0000");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_g_area_basic1021 = new TH1F("Graph_g_area_basic1021","Graph",100,0,88);
   Graph_g_area_basic1021->SetMinimum(0.9);
   Graph_g_area_basic1021->SetMaximum(6.1);
   Graph_g_area_basic1021->SetDirectory(nullptr);
   Graph_g_area_basic1021->SetStats(0);
   Graph_g_area_basic1021->SetLineWidth(2);
   Graph_g_area_basic1021->SetMarkerStyle(20);
   Graph_g_area_basic1021->SetMarkerSize(1.2);
   Graph_g_area_basic1021->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_area_basic1021->GetXaxis()->SetRange(0,91);
   Graph_g_area_basic1021->GetXaxis()->SetLabelFont(42);
   Graph_g_area_basic1021->GetXaxis()->SetLabelSize(0.05);
   Graph_g_area_basic1021->GetXaxis()->SetTitleSize(0.05);
   Graph_g_area_basic1021->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_area_basic1021->GetXaxis()->SetTitleFont(42);
   Graph_g_area_basic1021->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_area_basic1021->GetYaxis()->SetLabelFont(42);
   Graph_g_area_basic1021->GetYaxis()->SetLabelSize(0.05);
   Graph_g_area_basic1021->GetYaxis()->SetTitleSize(0.05);
   Graph_g_area_basic1021->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_area_basic1021->GetYaxis()->SetTitleFont(42);
   Graph_g_area_basic1021->GetZaxis()->SetLabelFont(42);
   Graph_g_area_basic1021->GetZaxis()->SetLabelSize(0.05);
   Graph_g_area_basic1021->GetZaxis()->SetTitleSize(0.05);
   Graph_g_area_basic1021->GetZaxis()->SetTitleOffset(1);
   Graph_g_area_basic1021->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_area_basic1021);
   
   gre->Draw("p");
   
   Double_t Area_fx1022[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t Area_fy1022[9] = { 4.765806, 4.31279, 3.662549, 2.973468, 2.431756, 1.975516, 1.603617, 1.326635, 1.153884 };
   Double_t Area_fex1022[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t Area_fey1022[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,Area_fx1022,Area_fy1022,Area_fex1022,Area_fey1022);
   gre->SetName("Area");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#ff0000");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#ff0000");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(24);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_Area1022 = new TH1F("Graph_Area1022","Graph",100,0,88);
   Graph_Area1022->SetMinimum(0.7926918);
   Graph_Area1022->SetMaximum(5.126998);
   Graph_Area1022->SetDirectory(nullptr);
   Graph_Area1022->SetStats(0);
   Graph_Area1022->SetLineWidth(2);
   Graph_Area1022->SetMarkerStyle(20);
   Graph_Area1022->SetMarkerSize(1.2);
   Graph_Area1022->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Area1022->GetXaxis()->SetLabelFont(42);
   Graph_Area1022->GetXaxis()->SetLabelSize(0.05);
   Graph_Area1022->GetXaxis()->SetTitleSize(0.05);
   Graph_Area1022->GetXaxis()->SetTitleOffset(1.4);
   Graph_Area1022->GetXaxis()->SetTitleFont(42);
   Graph_Area1022->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_Area1022->GetYaxis()->SetLabelFont(42);
   Graph_Area1022->GetYaxis()->SetLabelSize(0.05);
   Graph_Area1022->GetYaxis()->SetTitleSize(0.05);
   Graph_Area1022->GetYaxis()->SetTitleOffset(1.4);
   Graph_Area1022->GetYaxis()->SetTitleFont(42);
   Graph_Area1022->GetZaxis()->SetLabelFont(42);
   Graph_Area1022->GetZaxis()->SetLabelSize(0.05);
   Graph_Area1022->GetZaxis()->SetTitleSize(0.05);
   Graph_Area1022->GetZaxis()->SetTitleOffset(1);
   Graph_Area1022->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Area1022);
   
   gre->Draw("p");
   
   Double_t g_mult_basic_fx1023[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_mult_basic_fy1023[9] = { 5.75128, 5.433805, 4.853599, 4.041672, 3.277644, 2.556041, 1.996717, 1.571788, 1.292638 };
   Double_t g_mult_basic_fex1023[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_mult_basic_fey1023[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_mult_basic_fx1023,g_mult_basic_fy1023,g_mult_basic_fex1023,g_mult_basic_fey1023);
   gre->SetName("g_mult_basic");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#3366ff");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#3366ff");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(21);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_g_mult_basic1023 = new TH1F("Graph_g_mult_basic1023","Graph",100,0,88);
   Graph_g_mult_basic1023->SetMinimum(0.9);
   Graph_g_mult_basic1023->SetMaximum(6.1);
   Graph_g_mult_basic1023->SetDirectory(nullptr);
   Graph_g_mult_basic1023->SetStats(0);
   Graph_g_mult_basic1023->SetLineWidth(2);
   Graph_g_mult_basic1023->SetMarkerStyle(20);
   Graph_g_mult_basic1023->SetMarkerSize(1.2);
   Graph_g_mult_basic1023->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_mult_basic1023->GetXaxis()->SetRange(0,91);
   Graph_g_mult_basic1023->GetXaxis()->SetLabelFont(42);
   Graph_g_mult_basic1023->GetXaxis()->SetLabelSize(0.05);
   Graph_g_mult_basic1023->GetXaxis()->SetTitleSize(0.05);
   Graph_g_mult_basic1023->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_mult_basic1023->GetXaxis()->SetTitleFont(42);
   Graph_g_mult_basic1023->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_mult_basic1023->GetYaxis()->SetLabelFont(42);
   Graph_g_mult_basic1023->GetYaxis()->SetLabelSize(0.05);
   Graph_g_mult_basic1023->GetYaxis()->SetTitleSize(0.05);
   Graph_g_mult_basic1023->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_mult_basic1023->GetYaxis()->SetTitleFont(42);
   Graph_g_mult_basic1023->GetZaxis()->SetLabelFont(42);
   Graph_g_mult_basic1023->GetZaxis()->SetLabelSize(0.05);
   Graph_g_mult_basic1023->GetZaxis()->SetTitleSize(0.05);
   Graph_g_mult_basic1023->GetZaxis()->SetTitleOffset(1);
   Graph_g_mult_basic1023->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_mult_basic1023);
   
   gre->Draw("p");
   
   Double_t Multiplicity_fx1024[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t Multiplicity_fy1024[9] = { 4.958985, 4.477394, 3.765888, 3.028489, 2.457896, 1.987096, 1.608379, 1.332689, 1.170347 };
   Double_t Multiplicity_fex1024[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t Multiplicity_fey1024[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,Multiplicity_fx1024,Multiplicity_fy1024,Multiplicity_fex1024,Multiplicity_fey1024);
   gre->SetName("Multiplicity");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#3366ff");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#3366ff");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(25);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_Multiplicity1024 = new TH1F("Graph_Multiplicity1024","Graph",100,0,88);
   Graph_Multiplicity1024->SetMinimum(0.7914829);
   Graph_Multiplicity1024->SetMaximum(5.337849);
   Graph_Multiplicity1024->SetDirectory(nullptr);
   Graph_Multiplicity1024->SetStats(0);
   Graph_Multiplicity1024->SetLineWidth(2);
   Graph_Multiplicity1024->SetMarkerStyle(20);
   Graph_Multiplicity1024->SetMarkerSize(1.2);
   Graph_Multiplicity1024->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Multiplicity1024->GetXaxis()->SetLabelFont(42);
   Graph_Multiplicity1024->GetXaxis()->SetLabelSize(0.05);
   Graph_Multiplicity1024->GetXaxis()->SetTitleSize(0.05);
   Graph_Multiplicity1024->GetXaxis()->SetTitleOffset(1.4);
   Graph_Multiplicity1024->GetXaxis()->SetTitleFont(42);
   Graph_Multiplicity1024->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_Multiplicity1024->GetYaxis()->SetLabelFont(42);
   Graph_Multiplicity1024->GetYaxis()->SetLabelSize(0.05);
   Graph_Multiplicity1024->GetYaxis()->SetTitleSize(0.05);
   Graph_Multiplicity1024->GetYaxis()->SetTitleOffset(1.4);
   Graph_Multiplicity1024->GetYaxis()->SetTitleFont(42);
   Graph_Multiplicity1024->GetZaxis()->SetLabelFont(42);
   Graph_Multiplicity1024->GetZaxis()->SetLabelSize(0.05);
   Graph_Multiplicity1024->GetZaxis()->SetTitleSize(0.05);
   Graph_Multiplicity1024->GetZaxis()->SetTitleOffset(1);
   Graph_Multiplicity1024->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Multiplicity1024);
   
   gre->Draw("p");
   
   Double_t g_sub1_basic_fx1025[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_sub1_basic_fy1025[9] = { 5.511471, 5.186913, 4.632563, 3.866348, 3.09838, 2.432583, 1.892421, 1.469041, 1.187671 };
   Double_t g_sub1_basic_fex1025[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sub1_basic_fey1025[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_sub1_basic_fx1025,g_sub1_basic_fy1025,g_sub1_basic_fex1025,g_sub1_basic_fey1025);
   gre->SetName("g_sub1_basic");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#009900");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#009900");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(22);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_g_sub1_basic1025 = new TH1F("Graph_g_sub1_basic1025","Graph",100,0,88);
   Graph_g_sub1_basic1025->SetMinimum(0.9);
   Graph_g_sub1_basic1025->SetMaximum(6.1);
   Graph_g_sub1_basic1025->SetDirectory(nullptr);
   Graph_g_sub1_basic1025->SetStats(0);
   Graph_g_sub1_basic1025->SetLineWidth(2);
   Graph_g_sub1_basic1025->SetMarkerStyle(20);
   Graph_g_sub1_basic1025->SetMarkerSize(1.2);
   Graph_g_sub1_basic1025->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_sub1_basic1025->GetXaxis()->SetRange(0,91);
   Graph_g_sub1_basic1025->GetXaxis()->SetLabelFont(42);
   Graph_g_sub1_basic1025->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sub1_basic1025->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sub1_basic1025->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sub1_basic1025->GetXaxis()->SetTitleFont(42);
   Graph_g_sub1_basic1025->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_sub1_basic1025->GetYaxis()->SetLabelFont(42);
   Graph_g_sub1_basic1025->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sub1_basic1025->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sub1_basic1025->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sub1_basic1025->GetYaxis()->SetTitleFont(42);
   Graph_g_sub1_basic1025->GetZaxis()->SetLabelFont(42);
   Graph_g_sub1_basic1025->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sub1_basic1025->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sub1_basic1025->GetZaxis()->SetTitleOffset(1);
   Graph_g_sub1_basic1025->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sub1_basic1025);
   
   gre->Draw("p");
   
   Double_t Iterative_fx1026[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t Iterative_fy1026[9] = { 4.760086, 4.343077, 3.782544, 3.114327, 2.567826, 2.080083, 1.674147, 1.346345, 1.117035 };
   Double_t Iterative_fex1026[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t Iterative_fey1026[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,Iterative_fx1026,Iterative_fy1026,Iterative_fex1026,Iterative_fey1026);
   gre->SetName("Iterative");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#009900");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#009900");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(26);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_Iterative1026 = new TH1F("Graph_Iterative1026","Graph",100,0,88);
   Graph_Iterative1026->SetMinimum(0.7527301);
   Graph_Iterative1026->SetMaximum(5.124391);
   Graph_Iterative1026->SetDirectory(nullptr);
   Graph_Iterative1026->SetStats(0);
   Graph_Iterative1026->SetLineWidth(2);
   Graph_Iterative1026->SetMarkerStyle(20);
   Graph_Iterative1026->SetMarkerSize(1.2);
   Graph_Iterative1026->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Iterative1026->GetXaxis()->SetLabelFont(42);
   Graph_Iterative1026->GetXaxis()->SetLabelSize(0.05);
   Graph_Iterative1026->GetXaxis()->SetTitleSize(0.05);
   Graph_Iterative1026->GetXaxis()->SetTitleOffset(1.4);
   Graph_Iterative1026->GetXaxis()->SetTitleFont(42);
   Graph_Iterative1026->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_Iterative1026->GetYaxis()->SetLabelFont(42);
   Graph_Iterative1026->GetYaxis()->SetLabelSize(0.05);
   Graph_Iterative1026->GetYaxis()->SetTitleSize(0.05);
   Graph_Iterative1026->GetYaxis()->SetTitleOffset(1.4);
   Graph_Iterative1026->GetYaxis()->SetTitleFont(42);
   Graph_Iterative1026->GetZaxis()->SetLabelFont(42);
   Graph_Iterative1026->GetZaxis()->SetLabelSize(0.05);
   Graph_Iterative1026->GetZaxis()->SetTitleSize(0.05);
   Graph_Iterative1026->GetZaxis()->SetTitleOffset(1);
   Graph_Iterative1026->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Iterative1026);
   
   gre->Draw("p");
   
   TLegend *leg = new TLegend(0.18,0.8,0.89,0.91,NULL,"brNDC");
   leg->SetBorderSize(0);
   leg->SetTextSize(0.03);
   leg->SetLineColor(1);
   leg->SetLineStyle(1);
   leg->SetLineWidth(1);
   leg->SetFillColor(0);
   leg->SetFillStyle(0);
   TLegendEntry *entry=leg->AddEntry("g_poission_total","g_poission_total","l");
   entry->SetLineColor(1);
   entry->SetLineWidth(2);
   entry->SetMarkerColor(1);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1);
   entry->SetTextFont(42);
   entry=leg->AddEntry("g_poission_v2_star","g_poission_v2_star","l");

   ci = TColor::GetColor("#ff0000");
   entry->SetLineColor(ci);
   entry->SetLineStyle(1);
   entry->SetLineWidth(2);
   entry->SetMarkerColor(1);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1);
   entry->SetTextFont(42);
   entry=leg->AddEntry("g_poission_v3_star","g_poission_v3_star","l");

   ci = TColor::GetColor("#3366ff");
   entry->SetLineColor(ci);
   entry->SetLineStyle(2);
   entry->SetLineWidth(2);
   entry->SetMarkerColor(1);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1);
   entry->SetTextFont(42);
   entry=leg->AddEntry("g_poission_nfired","g_poission_nfired","l");

   ci = TColor::GetColor("#00ffff");
   entry->SetLineColor(ci);
   entry->SetLineStyle(3);
   entry->SetLineWidth(2);
   entry->SetMarkerColor(1);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1);
   entry->SetTextFont(42);
   entry=leg->AddEntry("g_poission_nalive","g_poission_nalive","l");

   ci = TColor::GetColor("#cc00ff");
   entry->SetLineColor(ci);
   entry->SetLineStyle(4);
   entry->SetLineWidth(2);
   entry->SetMarkerColor(1);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1);
   entry->SetTextFont(42);
   entry=leg->AddEntry("g_poission_calo_hists","g_poission_calo_hists","l");

   ci = TColor::GetColor("#00ffff");
   entry->SetLineColor(ci);
   entry->SetLineStyle(5);
   entry->SetLineWidth(2);
   entry->SetMarkerColor(1);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1);
   entry->SetTextFont(42);
   entry=leg->AddEntry("g_poission_v2_phenix","g_poission_v2_phenix","l");

   ci = TColor::GetColor("#cc6600");
   entry->SetLineColor(ci);
   entry->SetLineStyle(6);
   entry->SetLineWidth(2);
   entry->SetMarkerColor(1);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1);
   entry->SetTextFont(42);
   entry=leg->AddEntry("g_poission_v3_phenix","g_poission_v3_phenix","l");

   ci = TColor::GetColor("#990099");
   entry->SetLineColor(ci);
   entry->SetLineStyle(7);
   entry->SetLineWidth(2);
   entry->SetMarkerColor(1);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1);
   entry->SetTextFont(42);
   entry=leg->AddEntry("g_area_basic","Random Cones","p");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#ff0000");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(20);
   entry->SetMarkerSize(1.7);
   entry->SetTextFont(42);
   entry=leg->AddEntry("Area","Randomized #eta,#phi","p");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#ff0000");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(24);
   entry->SetMarkerSize(1.7);
   entry->SetTextFont(42);
   entry=leg->AddEntry("g_mult_basic","Random Cones","p");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#3366ff");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1.7);
   entry->SetTextFont(42);
   entry=leg->AddEntry("Multiplicity","Randomized #eta,#phi","p");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#3366ff");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(25);
   entry->SetMarkerSize(1.7);
   entry->SetTextFont(42);
   entry=leg->AddEntry("g_sub1_basic","Random Cones","p");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#009900");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(22);
   entry->SetMarkerSize(1.7);
   entry->SetTextFont(42);
   entry=leg->AddEntry("Iterative","Randomized #eta,#phi","p");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#009900");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(26);
   entry->SetMarkerSize(1.7);
   entry->SetTextFont(42);
   leg->Draw();
   c->Modified();
   c->SetSelected(c);
}
