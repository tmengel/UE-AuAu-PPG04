#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent35()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:34 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-3071.781,225.6143,17413.43);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_avg_et2_cent35_fx1156[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent35_fy1156[8] = { 36.30902, 170.0537, 1250.744, 3986.649, 8708.073, 14899.24, 21357.53, 12049.38 };
   Double_t g_avg_et2_cent35_fex1156[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent35_fey1156[8] = { 0.06096404, 0.361288, 3.52757, 14.5657, 37.23286, 70.47859, 107.7824, 63.34085 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent35_fx1156,g_avg_et2_cent35_fy1156,g_avg_et2_cent35_fex1156,g_avg_et2_cent35_fey1156);
   gre->SetName("g_avg_et2_cent35");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent351156 = new TH1F("Graph_g_avg_et2_cent351156","Graph",100,0,185.8);
   Graph_g_avg_et2_cent351156->SetMinimum(1);
   Graph_g_avg_et2_cent351156->SetMaximum(16389.17);
   Graph_g_avg_et2_cent351156->SetDirectory(nullptr);
   Graph_g_avg_et2_cent351156->SetStats(0);
   Graph_g_avg_et2_cent351156->SetLineWidth(2);
   Graph_g_avg_et2_cent351156->SetMarkerStyle(20);
   Graph_g_avg_et2_cent351156->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent351156->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent351156->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent351156->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent351156->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent351156->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent351156->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent351156->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent351156->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent351156->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent351156->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent351156->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent351156->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent351156->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent351156->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent351156->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent351156->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent351156->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent351156->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent351156->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent351156);
   
   gre->Draw("apl");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"70-72%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
