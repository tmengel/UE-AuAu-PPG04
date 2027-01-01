#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent20()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:34 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-83390.27,225.6143,472551.5);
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
   
   Double_t g_avg_et2_cent20_fx1141[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent20_fy1141[8] = { 176.2094, 1367.74, 16759.61, 78590.97, 210182.8, 404322.2, 624113.1, 365881.9 };
   Double_t g_avg_et2_cent20_fex1141[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent20_fey1141[8] = { 0.2843713, 2.687542, 37.15696, 185.6113, 512.3961, 1006.689, 1573.43, 932.4675 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent20_fx1141,g_avg_et2_cent20_fy1141,g_avg_et2_cent20_fex1141,g_avg_et2_cent20_fey1141);
   gre->SetName("g_avg_et2_cent20");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent201141 = new TH1F("Graph_g_avg_et2_cent201141","Graph",100,0,185.8);
   Graph_g_avg_et2_cent201141->SetMinimum(1);
   Graph_g_avg_et2_cent201141->SetMaximum(444754.4);
   Graph_g_avg_et2_cent201141->SetDirectory(nullptr);
   Graph_g_avg_et2_cent201141->SetStats(0);
   Graph_g_avg_et2_cent201141->SetLineWidth(2);
   Graph_g_avg_et2_cent201141->SetMarkerStyle(20);
   Graph_g_avg_et2_cent201141->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent201141->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent201141->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent201141->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent201141->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent201141->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent201141->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent201141->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent201141->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent201141->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent201141->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent201141->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent201141->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent201141->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent201141->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent201141->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent201141->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent201141->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent201141->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent201141->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent201141);
   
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
      tex = new TLatex(0.19,0.75,"40-42%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
